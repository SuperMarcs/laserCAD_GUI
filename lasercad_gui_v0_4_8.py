# -*- coding: utf-8 -*-
"""LaserCAD GUI v0.4.8: sequential geometric optics in FreeCAD."""
import os
from pathlib import Path
import math
import traceback
import csv
import numpy as np
import FreeCAD as App
import FreeCADGui as Gui
import Part
try:
    from PySide import QtCore, QtWidgets
except ImportError:
    try:
        from PySide6 import QtCore, QtWidgets
    except ImportError:
        from PySide2 import QtCore, QtWidgets

# The existing ray engine is self-contained. Avoid importing LaserCAD here:
# some LaserCAD versions create or activate a separate CAD document on import.

V = App.Vector
Z = V(0, 0, 1)
NAME = 'LaserCAD_GUI'


def arr(v):
    return np.array([v.x, v.y, v.z], dtype=float)


def vec(v):
    return V(*map(float, v))


def number(obj, name):
    v = getattr(obj, name)
    return float(v.Value if hasattr(v, 'Value') else v)


def components(doc):
    return sorted([o for o in doc.Objects if 'OpticalType' in o.PropertiesList],
                  key=lambda o: (o.Order, o.Name))


def prop(o, typ, name, value):
    o.addProperty(typ, name, 'Optics')
    setattr(o, name, value)


# Ordal et al., Applied Optics 24, 4493 (1985), Table I.
# Plasma and damping wavenumbers in cm^-1; bulk Drude approximation.
METALS = {'Gold': (72800., 215.), 'Silver': (72700., 145.),
          'Aluminium': (119000., 660.), 'Copper': (59600., 73.2),
          'Tungsten': (51700., 487.)}


PROTECTED = {'Protected silver': 'Silver', 'Protected gold': 'Gold', 'Protected aluminium': 'Aluminium'}
COATINGS = ['Constant', 'Ideal'] + list(METALS) + list(PROTECTED) + ['Custom n,k', 'Custom Drude']

def mirror_upgrade(o):
    if 'mirror' not in o.OpticalType: return
    for typ, name, value in [
        ('App::PropertyEnumeration', 'Coating', COATINGS),
        ('App::PropertyFloat', 'IndexN', 1.0),
        ('App::PropertyFloat', 'IndexK', 10.0),
        ('App::PropertyFloat', 'PlasmaWavenumber', 72800.0),
        ('App::PropertyFloat', 'DampingWavenumber', 215.0),
        ('App::PropertyFloat', 'EpsilonInfinity', 1.0),
        ('App::PropertyFloat', 'ProtectionThicknessNm', 100.0),
        ('App::PropertyFloat', 'ProtectionIndexN', 1.5),
        ('App::PropertyFloat', 'ProtectionIndexK', 0.0)]:
        if name not in o.PropertiesList: prop(o, typ, name, value)

    if list(o.getEnumerationsOfProperty('Coating')) != COATINGS:
        previous = str(o.Coating)
        o.Coating = COATINGS
        o.Coating = previous if previous in COATINGS else 'Constant'

def optical_index(o, wn):
    coating = str(o.Coating)
    if coating == 'Custom n,k':
        n, k = number(o,'IndexN'), number(o,'IndexK')
        if not (math.isfinite(n) and math.isfinite(k) and n>0 and k>=0):
            raise ValueError('Custom index requires n > 0 and k >= 0')
        return complex(n,k)
    if coating == 'Custom Drude':
        wp, gamma, einf = (number(o,x) for x in ('PlasmaWavenumber','DampingWavenumber','EpsilonInfinity'))
    else:
        wp, gamma = METALS[PROTECTED.get(coating, coating)]; einf = 1.
    if not all(map(math.isfinite,(wp,gamma,einf))) or wp<=0 or gamma<=0 or einf<=0:
        raise ValueError('Drude parameters must be finite and positive')
    return np.sqrt(einf-wp**2/(wn**2+1j*gamma*wn))


def fresnel(index, cosine):
    c = np.clip(cosine, 0., 1.)
    eps = index**2
    q = np.sqrt(eps-1+c*c+0j)
    rs = (c-q)/(c+q)
    rp = (eps*c-q)/(eps*c+q)
    return rs, rp


def coating_fresnel(index, cosine, wn, layer=None):
    if layer is None or layer[1] == 0:
        return fresnel(index, cosine)
    film, thickness_nm = layer
    c = np.clip(cosine, 0., 1.)
    e0, e1, e2 = 1., film**2, index**2
    q0 = c
    q1 = np.sqrt(e1-1+c*c+0j)
    q2 = np.sqrt(e2-1+c*c+0j)
    def interface(ei, ej, qi, qj):
        return (qi-qj)/(qi+qj), (ej*qi-ei*qj)/(ej*qi+ei*qj)
    s01,p01 = interface(e0,e1,q0,q1)
    s12,p12 = interface(e1,e2,q1,q2)
    phase = np.exp(4j*np.pi*wn*thickness_nm*1e-7*q1)
    return ((s01+s12*phase)/(1+s01*s12*phase),
            (p01+p12*phase)/(1+p01*p12*phase))


def protection_layer(o, coating):
    if coating not in PROTECTED:
        return None
    n,k,t = (number(o,x) for x in ('ProtectionIndexN','ProtectionIndexK','ProtectionThicknessNm'))
    if not all(map(math.isfinite,(n,k,t))) or n<=0 or k<0 or t<0:
        raise ValueError('Protection layer requires n > 0, k >= 0 and thickness >= 0')
    return complex(n,k), t


def two_hole_openings(obj):
    openings = []
    plate_radius = number(obj, 'Diameter') / 2
    for index in (1, 2):
        x, y = (number(obj, f'Hole{index}{axis}') for axis in ('X', 'Y'))
        radius = number(obj, f'Hole{index}Diameter') / 2
        if not all(map(math.isfinite, (x, y, radius))) or radius <= 0:
            raise ValueError(f'{obj.Label}: hole {index} needs finite offsets and a positive diameter.')
        if math.hypot(x, y) + radius >= plate_radius:
            raise ValueError(f'{obj.Label}: hole {index} must lie entirely inside the plate.')
        openings.append((x, y, radius))
    x1, y1, r1 = openings[0]
    x2, y2, r2 = openings[1]
    if math.hypot(x2-x1, y2-y1) <= r1+r2:
        raise ValueError(f'{obj.Label}: the two holes must be separate.')
    return openings


PARABOLIC_MIRROR = 'Off-axis parabolic mirror'


def parabola_parameters(obj):
    focal = number(obj, 'ParentFocalLength')
    offset = number(obj, 'OffAxisDistance')
    if not math.isfinite(focal) or focal <= 0 or not math.isfinite(offset) or offset < 0:
        raise ValueError(f'{obj.Label}: parent focal length must be positive and off-axis distance nonnegative.')
    return focal, offset


def parabola_shape(radius, thickness, focal, offset):
    # Revolve an exact quadratic meridian around the parent axis, then crop
    # its solid with a cylinder centered on the off-axis clear aperture.
    outer = offset + 2*radius
    vertex_z = -offset**2/(4*focal)
    far_z = vertex_z + outer**2/(4*focal)
    bottom = vertex_z - thickness
    start, end = V(-offset, 0, vertex_z), V(outer-offset, 0, far_z)
    foot_outer, foot_axis = V(outer-offset, 0, bottom), V(-offset, 0, bottom)
    meridian = Part.BezierCurve()
    meridian.setPoles([start, V(outer/2-offset, 0, vertex_z), end])
    profile = Part.Wire([
        meridian.toShape(), Part.makeLine(end, foot_outer),
        Part.makeLine(foot_outer, foot_axis), Part.makeLine(foot_axis, start),
    ])
    parent = Part.Face(profile).revolve(start, Z, 360)
    margin = max(1., thickness)
    crop = Part.makeCylinder(radius, far_z-bottom+2*margin, V(0, 0, bottom-margin))
    return parent.common(crop)


def parabola_hit(p, d, center, u, v, axis, radius, focal, offset):
    delta = p-center
    x, y, z = np.dot(delta, u), np.dot(delta, v), np.dot(delta, axis)
    dx, dy, dz = np.dot(d, u), np.dot(d, v), np.dot(d, axis)
    # Local surface: 4*f*z = x*(x+2*offset) + y*y.
    a = dx*dx + dy*dy
    b = 2*((x+offset)*dx + y*dy) - 4*focal*dz
    c = x*(x+2*offset) + y*y - 4*focal*z
    if a == 0:
        if b <= 0:
            return None
        distance = -c/b
    else:
        discriminant = b*b - 4*a*c
        if discriminant <= 0:
            return None
        # The larger root is front-facing. Avoid cancellation when b > 0.
        root = math.sqrt(discriminant)
        distance = -2*c/(b+root) if b > 0 else (root-b)/(2*a)
    if distance <= 1e-8:
        return None
    hit_x, hit_y = x+distance*dx, y+distance*dy
    if hit_x*hit_x + hit_y*hit_y > radius*radius:
        return None
    normal = axis - ((hit_x+offset)*u + hit_y*v)/(2*focal)
    return p+distance*d, normal/np.linalg.norm(normal)


def geometry(o):
    kind = o.OpticalType
    d = number(o, 'Diameter')
    t = number(o, 'Thickness')
    if not all(map(math.isfinite, (d, t))) or d <= 0 or t <= 0:
        raise ValueError(o.Label + ': diameter and thickness must be positive')
    a = d/2
    placement = o.Placement
    if kind == 'Aperture':
        outer = number(o, 'OuterDiameter')/2
        if outer <= a:
            raise ValueError(o.Label + ': outer diameter must exceed opening')
        shape = Part.makeCylinder(outer,t).cut(Part.makeCylinder(a,t))
    elif kind == PARABOLIC_MIRROR:
        shape = parabola_shape(a, t, *parabola_parameters(o))
    elif kind == 'Spherical mirror':
        R = number(o, 'CurvatureRadius')
        if abs(R) <= a:
            raise ValueError(o.Label + ': absolute curvature radius must exceed half diameter')
        r = abs(R)
        sag = r - math.sqrt(r*r-a*a)
        # local +Z is the front-facing normal; vertex is z=0.
        if R < 0:
            cap = Part.makeSphere(r,V(0,0,-r)).common(Part.makeCylinder(a,sag,V(0,0,-sag)))
            shape = cap.fuse(Part.makeCylinder(a,t,V(0,0,-sag-t)))
        else:
            blank = Part.makeCylinder(a,t+sag,V(0,0,-t))
            shape = blank.cut(Part.makeSphere(r,V(0,0,r)))
    elif kind in ('Thin lens', 'Cylindrical lens', 'Beam splitter', 'Filter'):
        shape = Part.makeCylinder(a,t,V(0,0,-t/2))
    elif kind == 'Two-hole aperture':
        shape = Part.makeCylinder(a, t)
        for x, y, radius in two_hole_openings(o):
            shape = shape.cut(Part.makeCylinder(radius, t+2, V(x, y, -1)))
    elif kind == 'Rectangular aperture':
        width=number(o,'OpeningWidth'); height=number(o,'OpeningHeight'); outer=number(o,'OuterDiameter')
        if min(width,height)<=0 or max(width,height)>=outer: raise ValueError('Invalid rectangular opening')
        shape=Part.makeBox(outer,outer,t,V(-outer/2,-outer/2,0)).cut(Part.makeBox(width,height,t,V(-width/2,-height/2,0)))
    elif kind == 'Flat mirror':
        shape = Part.makeCylinder(a,t,V(0,0,-t))
    else:
        shape = Part.makeCylinder(a,t,V(0,0,-t if kind == 'Source' else 0))
    o.Shape = shape
    o.Placement = placement
    colors = {'Source':(0.8,0.2,0.2),'Aperture':(0.25,0.25,0.25),'Detector':(0.2,0.45,0.8),'Filter':(0.35,0.65,0.75)}
    o.ViewObject.ShapeColor = colors['Aperture'] if kind in APERTURES else colors.get(kind,(0.75,0.8,0.85))
    if kind == 'Filter': o.ViewObject.Transparency = 65


def add(doc, kind):
    defaults = {
        'Source': ((0,0,0),(1,0,0),5,1),
        'Flat mirror': ((30,0,0),(-1,1,0),8,3),
        'Spherical mirror': ((30,0,0),(-1,1,0),8,3),
        PARABOLIC_MIRROR: ((60,0,0),(-1,0,0),25,3),
        'Aperture': ((30,10,0),(0,1,0),5,1),
        'Detector': ((30,1000,0),(0,1,0),50,5),
        'Thin lens': ((60,0,0),(1,0,0),25,2),
        'Cylindrical lens': ((60,0,0),(1,0,0),25,2),
        'Beam splitter': ((60,0,0),(-1,1,0),25,2),
        'Rectangular aperture': ((60,0,0),(1,0,0),5,1),
        'Two-hole aperture': ((60,0,0),(1,0,0),40,1),
        'Power sampling plane': ((100,0,0),(1,0,0),50,2),
        'Filter': ((60,0,0),(1,0,0),25,2)}
    p,n,d,t = defaults[kind]
    existing = components(doc)
    # The optical sequence is independent of CAD placement.
    insert_at = len(existing)
    if kind not in ('Source', 'Detector'):
        insert_at = next((i for i, x in enumerate(existing)
                          if x.OpticalType == 'Detector'), len(existing))
    if kind == 'Source':
        insert_at = 0
    for i, x in enumerate(existing):
        x.Order = 10 * (i + 1 + (i >= insert_at))
    order = 10 * (insert_at + 1)
    o = doc.addObject('Part::Feature',kind.replace(' ',''))
    o.Label = kind
    prop(o,'App::PropertyString','OpticalType',kind)
    o.setEditorMode('OpticalType',1)
    prop(o,'App::PropertyInteger','Order',order)
    prop(o,'App::PropertyLength','Diameter',d)
    prop(o,'App::PropertyLength','Thickness',t)
    if kind == 'Spherical mirror':
        prop(o,'App::PropertyFloat','CurvatureRadius',-5.0)
    if kind == PARABOLIC_MIRROR:
        prop(o, 'App::PropertyLength', 'ParentFocalLength', 25.0)
        prop(o, 'App::PropertyLength', 'OffAxisDistance', 50.0)
    if 'mirror' in kind:
        prop(o,'App::PropertyFloat','Reflectivity',1.0)
    if kind in ('Aperture','Rectangular aperture'):
        prop(o,'App::PropertyLength','OuterDiameter',40.0)
    if kind in APERTURES:
        add_surface_properties(o)
    if kind == 'Rectangular aperture':
        prop(o,'App::PropertyLength','OpeningWidth',5.0)
        prop(o,'App::PropertyLength','OpeningHeight',5.0)
    if kind == 'Two-hole aperture':
        for index, offset in ((1, -5.0), (2, 5.0)):
            prop(o, 'App::PropertyDistance', f'Hole{index}X', offset)
            prop(o, 'App::PropertyDistance', f'Hole{index}Y', 0.0)
            prop(o, 'App::PropertyLength', f'Hole{index}Diameter', 5.0)
    if kind in ('Thin lens','Cylindrical lens'):
        prop(o,'App::PropertyFloat','FocalLength',50.0)
    if kind == 'Beam splitter':
        prop(o,'App::PropertyFloat','Reflectivity',0.5)
        prop(o,'App::PropertyEnumeration','Branch',['Transmitted','Reflected'])
    if kind == 'Filter':
        prop(o,'App::PropertyEnumeration','FilterMode',['Constant transmission','Optical density','Spectral table'])
        prop(o,'App::PropertyFloat','Transmission',0.1)
        prop(o,'App::PropertyFloat','OpticalDensity',1.0)
        prop(o,'App::PropertyString','SpectralTransmission','400:0.1; 4000:0.1')
    if kind == 'Source':
        prop(o,'App::PropertyFloat','PowerW',1.0)
        prop(o,'App::PropertyEnumeration','Profile',['Gaussian','Uniform'])
        o.Profile = 'Gaussian'
        prop(o,'App::PropertyFloat','Wavenumber',1000.0)
    if kind == 'Source':
        source_upgrade(o)
    mirror_upgrade(o)
    o.Placement = App.Placement(V(*p),App.Rotation(Z,V(*n)))
    geometry(o)
    doc.recompute()
    return o


def source_upgrade(o):
    for typ,name,value in [
        ('App::PropertyString','Wavenumbers',''),
        ('App::PropertyEnumeration','SpectrumMode',['Single / list','Sweep']),
        ('App::PropertyFloat','SweepStart',400.0),
        ('App::PropertyFloat','SweepStop',4000.0),
        ('App::PropertyFloat','SweepStep',40.0),
        ('App::PropertyFloat','DivergenceMrad',0.0),
        ('App::PropertyFloat','WavefrontRadius',0.0),
        ('App::PropertyEnumeration','Polarization',['Unpolarized','Linear X','Linear Y'])]:
        if name not in o.PropertiesList: prop(o,typ,name,value)


def spectral_points(mode, raw, single, start, stop, step):
    if mode == 'Sweep':
        if not all(math.isfinite(x) for x in (start,stop,step)) or start<=0 or stop<start or step<=0:
            raise ValueError('Sweep requires 0 < start <= stop and a positive finite step.')
        ratio=(stop-start)/step
        if not math.isfinite(ratio) or ratio>2000:
            raise ValueError('Maximum 2001 spectral points; increase SweepStep.')
        n=int(math.floor(ratio+1e-10))
        points=[start+i*step for i in range(n+1)]
        if math.isclose(points[-1],stop,rel_tol=1e-12,abs_tol=1e-10): points[-1]=stop
        elif points[-1]<stop: points.append(stop)
    else:
        points=[float(x.strip()) for x in raw.split(',')] if raw.strip() else [single]
    if not points or len(points)>2001 or any(not math.isfinite(x) or x<=0 for x in points):
        raise ValueError('Use 1 to 2001 positive finite spectral points.')
    return sorted(set(points))


def filter_transmission(o, wn):
    mode = str(o.FilterMode)
    if mode == 'Constant transmission':
        value = number(o, 'Transmission')
    elif mode == 'Optical density':
        od = number(o, 'OpticalDensity')
        if not math.isfinite(od) or od < 0: raise ValueError('Optical density must be finite and nonnegative')
        value = 10.0**(-od)
    else:
        pairs = sorted(tuple(map(float, item.split(':'))) for item in str(o.SpectralTransmission).split(';') if item.strip())
        if len(pairs) < 2 or any(len(p)!=2 for p in pairs): raise ValueError('Use at least two wavenumber:transmission pairs separated by semicolons')
        x,y = np.asarray(pairs).T
        if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)) or np.any(x<=0) or np.any(np.diff(x)<=0) or np.any((y<0)|(y>1)):
            raise ValueError('Spectral table requires unique positive wavenumbers and transmissions from 0 to 1')
        if wn < x[0] or wn > x[-1]: raise ValueError('Wavenumber outside filter spectral table; extend the table explicitly')
        value = float(np.interp(wn,x,y))
    if not math.isfinite(value) or not 0 <= value <= 1: raise ValueError('Filter transmission must be between 0 and 1')
    return value


APERTURES = ('Aperture', 'Rectangular aperture', 'Two-hole aperture')
RAY_EPSILON = 1e-6  # mm
MAX_STRAY_BOUNCES = 50


def add_surface_properties(obj):
    for typ, name, default in (
        ('App::PropertyFloat', 'SpecularReflectance', 0.01),
        ('App::PropertyString', 'ReflectanceSpectrum', ''),
    ):
        if name not in obj.PropertiesList:
            prop(obj, typ, name, default)


def surface_reflectance(obj, wn):
    # Older aperture objects have the same default until upgraded in FreeCAD.
    raw = getattr(obj, 'ReflectanceSpectrum', '').strip()
    if not raw:
        value = float(getattr(obj, 'SpecularReflectance', 0.01))
        if not math.isfinite(value) or not 0 <= value <= 1:
            raise ValueError(f'{obj.Label}: SpecularReflectance must be between 0 and 1.')
        return value

    try:
        pairs = sorted(tuple(map(float, item.split(':'))) for item in raw.split(';') if item.strip())
        if len(pairs) < 2 or any(len(pair) != 2 for pair in pairs):
            raise ValueError
        x, y = np.asarray(pairs).T
        if (not np.all(np.isfinite(x)) or not np.all(np.isfinite(y))
                or np.any(x <= 0) or np.any(np.diff(x) <= 0) or np.any((y < 0) | (y > 1))):
            raise ValueError
    except ValueError:
        raise ValueError(f'{obj.Label}: use at least two unique positive cm^-1:fraction pairs, '
                         'with fractions from 0 to 1, separated by semicolons.') from None
    if not x[0] <= wn <= x[-1]:
        raise ValueError(f'{obj.Label}: {wn:g} cm^-1 is outside the reflectance spectrum.')
    return float(np.interp(wn, x, y))


def optical_surface(obj, wn):
    shape = obj.Shape.copy()
    if hasattr(obj, 'getGlobalPlacement') and hasattr(obj, 'Placement'):
        parent_placement = obj.getGlobalPlacement().multiply(obj.Placement.inverse())
        shape.Placement = parent_placement.multiply(shape.Placement)
    if shape.isNull() or not shape.Faces:
        raise ValueError(f'{obj.Label}: a CAD shape with faces is required.')
    return shape, shape.Faces, surface_reflectance(obj, wn), obj.Label


def nearest_surface(surfaces, p, d, limit, tolerance=RAY_EPSILON):
    """Find the nearest forward intersection with a trimmed CAD face."""
    if limit <= tolerance:
        return None
    origin = vec(p)
    edge = Part.makeLine(origin, vec(p + limit*d))
    edge_bounds = edge.BoundBox
    nearest = None
    for shape, faces, reflectance, label in surfaces:
        if not shape.BoundBox.intersect(edge_bounds):
            continue
        for face in faces:
            if not face.BoundBox.intersect(edge_bounds):
                continue
            for vertex in face.section(edge).Vertexes:
                q = arr(vertex.Point)
                distance = float(np.dot(q-p, d))
                if not tolerance < distance < limit:
                    continue
                u, v = face.Surface.parameter(vertex.Point)
                normal = arr(face.normalAt(u, v))
                nearest = q, normal, reflectance, label
                limit = distance
    return nearest


class StrayTrace:
    def __init__(self, doc, apertures, wn, input_power, cutoff_percent, source, segment, tail):
        self.apertures = {obj.Name: optical_surface(obj, wn) for obj in apertures}
        housing = [optical_surface(obj, wn) for obj in doc.Objects
                   if getattr(obj, 'StrayHousing', False)]
        self.surfaces = list(self.apertures.values()) + housing
        self.bounds = [(arr(shape.BoundBox.Center), shape.BoundBox.DiagonalLength/2)
                       for shape, _, _, _ in self.surfaces]
        self.threshold = input_power * cutoff_percent / 100
        self.source = source
        self.segment = segment
        self.tail = tail
        self.pending = []
        self.absorbed = {}
        self.reflected = {}
        self.returned = self.escaped = self.below_cutoff = self.bounce_limit = 0.0

    def reflect(self, batch, i, hit, direction, power):
        q, normal, reflectance, label = hit
        reflected = power * reflectance
        self.absorbed[label] = self.absorbed.get(label, 0.) + power - reflected
        self.reflected[label] = self.reflected.get(label, 0.) + reflected
        if reflected > 0:
            outgoing = direction - 2*np.dot(direction, normal)*normal
            batch.append((i, q, outgoing, reflected))

    def finish(self):
        center, axis, radius = self.source
        batch = self.pending
        for _ in range(MAX_STRAY_BOUNCES):
            if not batch:
                break
            power = sum(ray[3] for ray in batch)
            if power < self.threshold:
                self.below_cutoff += power
                batch = []
                break
            following = []
            for i, p, d, weight in batch:
                returned = plane(p, d, center, axis) if np.dot(d, axis) < 0 else None
                if returned is not None and np.linalg.norm(returned-center) > radius:
                    returned = None
                limit = (np.linalg.norm(returned-p) if returned is not None else
                         max(np.linalg.norm(c-p)+r for c, r in self.bounds) + 1.)
                hit = nearest_surface(self.surfaces, p, d, limit)
                if hit is not None:
                    self.segment(i, p, hit[0], 'Stray reflections')
                    self.reflect(following, i, hit, d, weight)
                elif returned is not None:
                    self.segment(i, p, returned, 'Stray reflections')
                    self.returned += weight
                else:
                    self.segment(i, p, p+self.tail*d, 'Stray reflections')
                    self.escaped += weight
            batch = following
        self.bounce_limit += sum(ray[3] for ray in batch)
        report = [f'Stray power: returned to source {self.returned:.8g} W | '
                  f'escaped {self.escaped:.8g} W | below cutoff {self.below_cutoff:.8g} W | '
                  f'bounce limit {self.bounce_limit:.8g} W']
        for label, absorbed in self.absorbed.items():
            report.append(f'  {label}: absorbed {absorbed:.8g} W | '
                          f'reflected across all hits {self.reflected[label]:.8g} W')
        return report


def clear(doc):
    for o in list(doc.Objects):
        if 'LaserCADResult' in o.PropertiesList and o.LaserCADResult:
            doc.removeObject(o.Name)
    doc.recompute()


def plane(p,d,c,n):
    den = np.dot(d,n)
    if abs(den)<1e-10:
        return None
    t = np.dot(c-p,n)/den
    return p+t*d if t>1e-8 else None


def run(doc, resolution, shown, tail, wn=None, draw=True, radiometric=False, show_gaussian_tails=False, detector_data=None, display_only=False, stray_cutoff=None):
    elems = components(doc)
    if not elems or elems[0].OpticalType != 'Source' or sum(o.OpticalType=='Source' for o in elems)!=1:
        raise ValueError('Use exactly one Source, first in optical Order.')
    for i, o in enumerate(elems[:-1]):
        if o.OpticalType == 'Detector':
            raise ValueError(f'{o.Label} (Order {o.Order}) is an absorbing detector. Move it to the end of the sequence, or use a Power sampling plane for intermediate measurements.')
    for o in elems:
        mirror_upgrade(o)
        geometry(o)
    if draw: clear(doc)
    else: shown=0
    src = elems[0]
    source_upgrade(src)
    if wn is None: wn=number(src,'Wavenumber')
    w = number(src,'Diameter')/2
    power = number(src,'PowerW')
    if power < 0 or wn<=0:
        raise ValueError('Source power must be nonnegative and wavenumber positive.')
    s = arr(src.Placement.Base)
    rot = src.Placement.Rotation
    d0 = arr(rot.multVec(Z))
    u = arr(rot.multVec(V(1,0,0)))
    v = arr(rot.multVec(V(0,1,0)))
    # Full Gaussian sampled to 3w (omitted power exp(-18)); uniform to radius w.
    extent = 3*w if str(src.Profile)=='Gaussian' and (not display_only or show_gaussian_tails) else w
    grid = (np.arange(resolution)+0.5)*2*extent/resolution-extent
    X,Y = np.meshgrid(grid,grid)
    mask = X*X+Y*Y<=extent*extent
    xy = np.column_stack((X[mask],Y[mask]))
    weights = np.exp(-2*np.sum(xy**2,axis=1)/w**2) if str(src.Profile)=='Gaussian' else np.ones(len(xy))
    weights = weights/weights.sum()*power
    origins = s+xy[:,0,None]*u+xy[:,1,None]*v
    dirs = np.tile(d0,(len(xy),1))
    divergence=number(src,'DivergenceMrad')/1000
    curvature=number(src,'WavefrontRadius')
    slope=divergence/w + (1/curvature if curvature else 0)
    dirs += slope*(xy[:,0,None]*u+xy[:,1,None]*v)
    dirs /= np.linalg.norm(dirs,axis=1)[:,None]
    # Two incoherent Jones channels in global Cartesian coordinates.
    # Project source polarization onto each ray's transverse plane.
    pol_u = u - (dirs @ u)[:,None]*dirs
    pol_u /= np.linalg.norm(pol_u,axis=1)[:,None]
    pol_v = np.cross(dirs,pol_u)
    fields = np.stack((pol_u,pol_v),axis=1).astype(complex)
    pol = str(src.Polarization)
    if pol=='Unpolarized': fields /= np.sqrt(2.)
    elif pol=='Linear X': fields[:,1]=0
    else: fields[:,0]=0
    active = np.ones(len(xy),dtype=bool)
    # Display radius is independent of the physical integration domain.
    candidates = np.arange(len(xy))
    if str(src.Profile) == 'Gaussian' and not show_gaussian_tails:
        candidates = np.flatnonzero(np.sum(xy**2, axis=1) <= w**2)
    display = set(candidates[np.linspace(0, len(candidates)-1,
                  min(shown, len(candidates)), dtype=int)]) if shown and len(candidates) else set()
    lines = {'Incident and reflected':[], 'Transmitted':[], 'Detected':[], 'Missed or blocked':[], 'Stray reflections':[]}
    report = [('Radiometric Fresnel' if radiometric else 'Geometrical')+' simulation (sequential)',f'Input: {power:.8g} W | {wn:.6g} cm^-1']
    def segment(i,p,q,key):
        if i in display and np.all(np.isfinite(q)) and np.linalg.norm(q-p)>1e-8:
            lines[key].append(Part.makeLine(vec(p),vec(q)))
    if display_only and display:
        max_radius = float(np.max(np.linalg.norm(xy[list(display)],axis=1)))
        App.Console.PrintMessage(f'LaserCAD display: nominal diameter {2*w:g} mm; maximum sampled diameter {2*max_radius:.6g} mm at source plane.\n')
    apertures = [obj for obj in elems if obj.OpticalType in APERTURES]
    stray = (StrayTrace(doc, apertures, wn, power, stray_cutoff, (s, d0, w), segment, tail)
             if stray_cutoff is not None and apertures else None)
    passed_aperture = False
    for o in elems[1:]:
        kind=o.OpticalType
        c=arr(o.Placement.Base)
        n=arr(o.Placement.Rotation.multVec(Z))
        a=number(o,'Diameter')/2
        thick=number(o,'Thickness')
        before=weights[active].sum()
        hits=[]
        hit_power=0.0
        forward_hits=0
        model=None
        local_u=arr(o.Placement.Rotation.multVec(V(1,0,0)))
        local_v=arr(o.Placement.Rotation.multVec(V(0,1,0)))
        if kind in ('Thin lens','Cylindrical lens') and abs(number(o,'FocalLength'))<1e-10: raise ValueError('FocalLength cannot be zero')
        if kind=='Filter':
            T = filter_transmission(o, wn)
            report.append(f'{o.Label}: filter transmission {100*T:.6g}% at {wn:g} cm^-1')
        if kind=='Beam splitter' and not 0<=number(o,'Reflectivity')<=1: raise ValueError('Reflectivity must be 0 to 1')
        if 'mirror' in kind:
            refl=number(o,'Reflectivity')
            if not 0<=refl<=1:
                raise ValueError(o.Label+': reflectivity must be 0 to 1')
            R=number(o,'CurvatureRadius') if kind=='Spherical mirror' else 0
            model=True
            coating=str(o.Coating) if radiometric else 'Constant'
            index=optical_index(o,wn) if coating not in ('Constant','Ideal') else None
            layer=protection_layer(o,coating)
            intercepted=0.0
            if layer is not None:
                report.append(f'{o.Label}: illustrative protective film {layer[1]:g} nm, index {layer[0]}; replace with actual coating data')
            if index is not None:
                report.append(f'{o.Label}: {coating}, n={index.real:.6g}, k={index.imag:.6g}')
        parabola = parabola_parameters(o) if kind == PARABOLIC_MIRROR else None
        openings = two_hole_openings(o) if kind == 'Two-hole aperture' else ()
        for i in np.flatnonzero(active):
            p=origins[i].copy(); d=dirs[i].copy()
            key='Transmitted' if passed_aperture else 'Incident and reflected'
            if model is not None:
                if parabola is not None:
                    hit = parabola_hit(p, d, c, local_u, local_v, n, a, *parabola)
                    q = hit[0] if hit is not None else None
                elif R:
                    center=c+R*n
                    delta=p-center; b=np.dot(delta,d)
                    disc=b*b-np.dot(delta,delta)+R*R
                    if disc<0:
                        q=None
                    else:
                        root=math.sqrt(disc)
                        t=-b-root if R<0 else -b+root
                        q=p+t*d if t>1e-8 else None
                else:
                    q=plane(p,d,c,n)
                valid=False
                if q is not None:
                    off=q-c; radial=off-np.dot(off,n)*n
                    if parabola is not None:
                        normal = hit[1]
                    else:
                        normal=(q-center)/abs(R)*(-1 if R>0 else 1) if R else n
                    valid=(np.linalg.norm(radial)<=a and np.dot(normal,n)>0 and np.dot(d,normal)<0)
                if not valid:
                    segment(i,p,p+tail*d,'Missed or blocked'); active[i]=False; continue
                nd=d-2*np.dot(d,normal)*normal
                nd=nd/np.linalg.norm(nd)
                segment(i,p,q,key)
                intercepted += weights[i]
                # Local s/p bases; use transported source basis at normal incidence.
                sv=np.cross(d,normal)
                if np.linalg.norm(sv)<1e-10:
                    sv=local_u-np.dot(local_u,d)*d
                sv/=np.linalg.norm(sv)
                pi=np.cross(sv,d); pr=np.cross(sv,nd)
                if index is not None:
                    rs,rp=coating_fresnel(index,-np.dot(d,normal),wn,layer)
                else:
                    amp=np.sqrt(1.0 if coating=='Ideal' else refl)
                    rs,rp=-amp,amp
                if radiometric:
                    old=fields[i]
                    new=(old@sv)[:,None]*rs*sv+(old@pi)[:,None]*rp*pr
                    factor=float(np.sum(np.abs(new)**2))
                    weights[i]*=factor
                    if factor>0: fields[i]=new/np.sqrt(factor)
                    else: fields[i]=0; active[i]=False
                else: weights[i]*=refl
                origins[i]=q; dirs[i]=nd
                hit_power+=weights[i]
            else:
                q=plane(p,d,c,n)
                if q is None or (kind in (*APERTURES, 'Detector', 'Power sampling plane') and np.dot(d,n)<=1e-10):
                    segment(i,p,p+tail*d,'Missed or blocked'); active[i]=False; continue
                forward_hits += 1
                inside=np.linalg.norm(q-c)<=a
                if kind in APERTURES:
                    exitp=q+thick/np.dot(d,n)*d
                    passes=inside and np.linalg.norm(exitp-c-thick*n)<=a
                    if kind=='Rectangular aperture':
                        def within(r): return abs(np.dot(r,local_u))<=number(o,'OpeningWidth')/2 and abs(np.dot(r,local_v))<=number(o,'OpeningHeight')/2
                        passes=within(q-c) and within(exitp-c-thick*n)
                    if openings:
                        # A straight segment lies inside a cylindrical bore when both
                        # ends are inside the same circular opening.
                        entry = q-c
                        exit_offset = exitp-c
                        x0, y0 = np.dot(entry, local_u), np.dot(entry, local_v)
                        x1, y1 = np.dot(exit_offset, local_u), np.dot(exit_offset, local_v)
                        passes = any(
                            (x0-x)**2 + (y0-y)**2 < radius**2
                            and (x1-x)**2 + (y1-y)**2 < radius**2
                            for x, y, radius in openings
                        )
                    if stray is not None and (not openings or not passes):
                        # Verify both plate faces and the bore against the actual CAD solid.
                        hit = nearest_surface(
                            [stray.apertures[o.Name]], p, d,
                            float(np.dot(exitp-p, d)) + RAY_EPSILON
                        )
                        if hit is not None:
                            segment(i, p, hit[0], 'Missed or blocked')
                            stray.reflect(stray.pending, i, hit, d, weights[i])
                            active[i] = False
                            continue
                        # Outside the finite plate there is no material to absorb the ray.
                        passes = True
                    if passes:
                        segment(i,p,exitp,key); origins[i]=exitp; hit_power+=weights[i]
                    else:
                        segment(i,p,q,'Missed or blocked'); active[i]=False
                elif kind == 'Filter':
                    # Ideal zero-power attenuator at its centre plane; no refraction.
                    segment(i,p,q,key if inside else 'Missed or blocked')
                    if not inside:
                        active[i]=False; continue
                    weights[i] *= T
                    origins[i]=q; hit_power+=weights[i]
                    if T == 0: active[i]=False
                elif kind in ('Thin lens','Cylindrical lens','Beam splitter'):
                    if not inside:
                        segment(i,p,q,'Missed or blocked'); active[i]=False; continue
                    segment(i,p,q,key)
                    if kind=='Beam splitter':
                        r=number(o,'Reflectivity')
                        if str(o.Branch)=='Reflected':
                            nd=d-2*np.dot(d,n)*n; weights[i]*=r
                        else:
                            nd=d; weights[i]*=1-r
                    else:
                        axis=n if np.dot(d,n)>0 else -n
                        offset=q-c
                        if kind=='Cylindrical lens': offset=np.dot(offset,local_u)*local_u
                        nd=d/abs(np.dot(d,n))-offset/number(o,'FocalLength')
                    nd=nd/np.linalg.norm(nd)
                    if radiometric:
                        # Minimal rotation for ideal lens; mirror-like transport for reflected splitter.
                        if kind=='Beam splitter' and str(o.Branch)=='Reflected':
                            fields[i] = fields[i] - 2*(fields[i]@n)[:,None]*n
                        else:
                            axis=np.cross(d,nd); cosine=np.dot(d,nd)
                            if cosine > -1+1e-10:
                                fields[i] += np.cross(axis,fields[i])+np.cross(axis,np.cross(axis,fields[i]))/(1+cosine)
                            else:
                                raise ValueError('Unsupported 180 degree lens deflection')
                    dirs[i]=nd; origins[i]=q; hit_power+=weights[i]
                elif kind in ('Detector','Power sampling plane'):
                    segment(i,p,q,'Detected' if inside else 'Missed or blocked')
                    if inside:
                        hit_power+=weights[i]
                        if detector_data is not None:
                            hits.append((np.dot(q-c,local_u),np.dot(q-c,local_v),weights[i]))
                    if kind=='Detector': active[i]=False
                    else: origins[i]=q
        if model is None and before > 0 and forward_hits == 0:
            report.append(f'WARNING: {o.Label}: no forward intersections. Check optical Order, Placement and orientation.')
        if before == 0:
            report.append(f'WARNING: {o.Label}: no incident power remains.')
        if detector_data is not None and kind in ('Detector','Power sampling plane'):
            detector_data.append(dict(name=o.Name,label=o.Label,wn=wn,radius=a,input=power,
                incident=float(before),hits=np.asarray(hits,dtype=float).reshape(-1,3)))
        if model is not None:
            report.append(f'  Mirror intercepted {intercepted:.8g} W; reflected {hit_power:.8g} W; coating loss {intercepted-hit_power:.8g} W')
        if kind in APERTURES: passed_aperture=True
        report.append(f'{o.Order} | {o.Label}: {hit_power:.8g} W ({100*hit_power/power if power else 0:.5g}% input); incident bundle {before:.8g} W')
    for i in np.flatnonzero(active):
        segment(i,origins[i],origins[i]+tail*dirs[i],'Transmitted' if passed_aperture else 'Incident and reflected')
    if stray is not None:
        report.extend(stray.finish())
    colors={'Stray reflections':(0.65,0.3,1.), 'Incident and reflected':(1.,0.15,0.15),'Transmitted':(1.,0.4,0.1),'Detected':(0.,0.8,0.2),'Missed or blocked':(0.7,0.55,0.15)}
    for label,edges in lines.items():
        if edges:
            o=doc.addObject('Part::Feature','OpticalRays')
            o.Label=label
            prop(o,'App::PropertyBool','LaserCADResult',True)
            o.Shape=Part.makeCompound(edges)
            o.ViewObject.LineColor=colors[label]
    doc.recompute()
    return '\n'.join(report)


def record_power(record):
    return float(record['power']) if 'power' in record else float(record['hits'][:,2].sum())

def detector_histogram(record, bins):
    a=record['radius']; h=record['hits']
    edges=np.linspace(-a,a,bins+1)
    power,_,_=np.histogram2d(h[:,1],h[:,0],bins=(edges,edges),weights=h[:,2])
    dx=edges[1]-edges[0]
    return power,edges,dx


class DetectorAnalysis(QtWidgets.QDialog):
    def __init__(self,parent,records):
        super().__init__(parent)
        self.setWindowTitle('LaserCAD detector analysis - ray optics')
        self.resize(930,760)
        self.records=records
        layout=QtWidgets.QVBoxLayout(self)
        self.choice=QtWidgets.QComboBox()
        for r in records:
            self.choice.addItem(f"{r['label']} ({r['name']}) | {r['wn']:g} cm^-1")
        layout.addWidget(self.choice)
        self.bins=QtWidgets.QSpinBox(); self.bins.setRange(5,200); self.bins.setValue(30)
        row=QtWidgets.QHBoxLayout(); row.addWidget(QtWidgets.QLabel('Histogram bins per axis')); row.addWidget(self.bins); layout.addLayout(row)
        self.summary=QtWidgets.QLabel(); self.summary.setWordWrap(True); layout.addWidget(self.summary)
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        self.figure=Figure(figsize=(8,6)); self.canvas=FigureCanvasQTAgg(self.figure); layout.addWidget(self.canvas,1)
        row=QtWidgets.QHBoxLayout()
        for label,callback in [('Export ray hits CSV',self.export_hits),('Export map CSV',self.export_map),('Export spectral summary CSV',self.export_summary),('Save figure',self.save_figure)]:
            b=QtWidgets.QPushButton(label); b.clicked.connect(callback); row.addWidget(b)
        layout.addLayout(row)
        self.choice.currentIndexChanged.connect(self.update_plot); self.bins.valueChanged.connect(self.update_plot)
        self.update_plot()
    def record(self): return self.records[self.choice.currentIndex()]
    def update_plot(self,*args):
        from matplotlib.patches import Circle
        r=self.record(); h=r['hits']; a=r['radius']; P=record_power(r); pin=r['input']
        power,edges,dx=detector_histogram(r,self.bins.value()); centers=(edges[:-1]+edges[1:])/2
        self.summary.setText(f"Power: {P:.9g} W | Input transmission: {100*P/pin if pin else 0:.6g}% | Rays: {r.get('count',len(h))} | {10000/r['wn']:.6g} um. Map: bin-averaged irradiance, not a diffraction field.")
        self.figure.clear(); ax=self.figure.add_subplot(221); px=self.figure.add_subplot(222); py=self.figure.add_subplot(223); sp=self.figure.add_subplot(224)
        im=ax.imshow(power/dx**2,origin='lower',extent=(-a,a,-a,a),cmap='inferno'); ax.add_patch(Circle((0,0),a,fill=False,color='cyan')); ax.set(xlabel='Local x (mm)',ylabel='Local y (mm)',title='Irradiance (W/mm²)'); self.figure.colorbar(im,ax=ax,shrink=.8)
        px.plot(centers,power.sum(axis=0)/dx); px.set(xlabel='Local x (mm)',ylabel='W/mm',title='Integrated X profile'); px.grid(alpha=.25)
        py.plot(centers,power.sum(axis=1)/dx); py.set(xlabel='Local y (mm)',ylabel='W/mm',title='Integrated Y profile'); py.grid(alpha=.25)
        series=sorted((q['wn'],100*record_power(q)/q['input'] if q['input'] else 0) for q in self.records if q['name']==r['name'])
        if r.get('summary_only'):
            for axis in (ax,px,py):
                axis.clear(); axis.text(.5,.5,'Power-only point: no spatial data',ha='center',va='center',transform=axis.transAxes); axis.set_axis_off()
        sp.plot([q[0] for q in series],[q[1] for q in series],'o-'); sp.set(xlabel='Wavenumber (cm^-1)',ylabel='Input transmission (%)',title='Spectral comparison'); sp.grid(alpha=.25)
        self.figure.tight_layout(); self.canvas.draw_idle()
    def filename(self,title,default,filter):
        configured = os.environ.get('LASERCAD_GUI_EXPORT_DIR')
        directory = Path(configured).expanduser() if configured else Path.home()
        if not directory.is_dir():
            directory = Path.home()
        return QtWidgets.QFileDialog.getSaveFileName(
            self, title, str(directory / default), filter
        )[0]
    def export_hits(self):
        if self.record().get('summary_only'):
            QtWidgets.QMessageBox.information(self,'No ray data','Disable power-only storage and rerun for spatial data.'); return
        path=self.filename('Export ray hits','detector_hits.csv','CSV (*.csv)')
        if path: np.savetxt(path,self.record()['hits'],delimiter=',',header='x_mm,y_mm,power_W',comments='')
    def export_map(self):
        if self.record().get('summary_only'):
            QtWidgets.QMessageBox.information(self,'No map data','Disable power-only storage and rerun for spatial data.'); return
        path=self.filename('Export map','detector_map.csv','CSV (*.csv)')
        if path:
            p,e,dx=detector_histogram(self.record(),self.bins.value()); c=(e[1:]+e[:-1])/2; x,y=np.meshgrid(c,c)
            np.savetxt(path,np.column_stack((x.ravel(),y.ravel(),p.ravel(),(p/dx**2).ravel())),delimiter=',',header='x_mm,y_mm,power_W,irradiance_W_per_mm2',comments='')
    def export_summary(self):
        path=self.filename('Export spectral summary','detector_spectrum.csv','CSV (*.csv)')
        if path:
            with open(path,'w',encoding='utf-8',newline='') as f:
                w=csv.writer(f); w.writerow(['detector','wavenumber_cm-1','wavelength_um','input_W','incident_bundle_W','detected_W','input_transmission','hit_count'])
                for r in self.records:
                    p=record_power(r); w.writerow([r['label'],r['wn'],10000/r['wn'],r['input'],r['incident'],p,p/r['input'] if r['input'] else 0,r.get('count',len(r['hits']))])
    def save_figure(self):
        path=self.filename('Save figure','detector_analysis.png','PNG (*.png)')
        if path: self.figure.savefig(path,dpi=200)


class Panel(QtWidgets.QDockWidget):
    def __init__(self,parent):
        super().__init__('LaserCAD GUI v0.4.8',parent)
        self.setObjectName('LaserCADPrototypeDock')
        body=QtWidgets.QWidget(); self.setWidget(body)
        layout=QtWidgets.QVBoxLayout(body)
        self.kind=QtWidgets.QComboBox(); self.kind.addItems(['Source','Flat mirror','Spherical mirror',PARABOLIC_MIRROR,'Thin lens','Cylindrical lens','Beam splitter','Filter','Aperture','Rectangular aperture','Two-hole aperture','Detector','Power sampling plane'])
        layout.addWidget(self.kind)
        self.button(layout,'Add component',self.add_one)
        self.button(layout,'Remove selected component',self.remove)
        self.button(layout,'Refresh geometry / list',self.refresh)
        self.button(layout,'Create example attenuator (new document)',self.example)
        self.items=QtWidgets.QListWidget(); layout.addWidget(self.items)
        self.items.itemClicked.connect(self.select)
        self.button(layout,'Move selected earlier in optical sequence',lambda: self.move_order(-1))
        self.button(layout,'Move selected later in optical sequence',lambda: self.move_order(1))
        layout.addWidget(QtWidgets.QLabel('Sequence is independent of Placement. Source first, absorbing detector last.'))
        layout.addWidget(QtWidgets.QLabel('Edit Placement, Order and Optics in FreeCAD Data properties.'))
        self.res=QtWidgets.QSpinBox(); self.res.setRange(11,1001); self.res.setValue(101)
        layout.addWidget(QtWidgets.QLabel('Calculation grid (per axis)')); layout.addWidget(self.res)
        self.shown=QtWidgets.QSpinBox(); self.shown.setRange(1,10000); self.shown.setValue(500)
        layout.addWidget(QtWidgets.QLabel('Maximum displayed input rays')); layout.addWidget(self.shown)
        self.tails=QtWidgets.QCheckBox('Display Gaussian tails (up to 3w)'); self.tails.setChecked(False); layout.addWidget(self.tails)
        self.mode=QtWidgets.QComboBox(); self.mode.addItems(['Geometrical','Radiometric Fresnel'])
        layout.addWidget(QtWidgets.QLabel('Simulation mode')); layout.addWidget(self.mode)
        self.button(layout,'Configure frequency sweep',self.configure_sweep)
        self.summary_only=QtWidgets.QCheckBox('Sweep: store power only (less memory)'); self.summary_only.setChecked(True); layout.addWidget(self.summary_only)
        self.stray = QtWidgets.QCheckBox('Trace aperture and housing reflections')
        layout.addWidget(self.stray)
        self.stray_cutoff = QtWidgets.QDoubleSpinBox()
        self.stray_cutoff.setDecimals(4)
        self.stray_cutoff.setRange(0, 100)
        self.stray_cutoff.setValue(0.1)
        self.stray_cutoff.setSuffix(' %')
        layout.addWidget(QtWidgets.QLabel('Stray cutoff (% of original source power)'))
        layout.addWidget(self.stray_cutoff)
        self.button(layout, 'Mark selected CAD objects as housing', self.mark_housing)
        self.records=[]
        self.analysis_window=None
        self.button(layout,'Run simulation',self.simulate)
        self.button(layout,'Detector analysis (last run)',self.analyze)
        self.button(layout,'Clear rays',lambda: clear(self.doc()))
        self.button(layout,'Fit view',lambda: Gui.activeDocument().activeView().fitAll())
        self.output=QtWidgets.QPlainTextEdit(); self.output.setReadOnly(True); layout.addWidget(self.output)
        self.active_name = object()
        self.sync_document()
        self.document_timer = QtCore.QTimer(self)
        self.document_timer.timeout.connect(self.sync_document)
        self.document_timer.start(500)
    def sync_document(self):
        doc = App.ActiveDocument
        name = doc.Name if doc else None
        if name != self.active_name:
            self.active_name = name
            self.records = []
            if self.analysis_window is not None:
                self.analysis_window.close(); self.analysis_window = None
            self.refresh(rebuild=False)
            self.output.setPlainText('Active document: '+name if name else 'Open or create a FreeCAD document to add optics.')
    def button(self,layout,label,action):
        b=QtWidgets.QPushButton(label); layout.addWidget(b)
        b.clicked.connect(lambda checked=False: self.safe(action))
    def safe(self,action):
        try: action()
        except Exception as e:
            self.output.setPlainText(str(e))
            App.Console.PrintError(traceback.format_exc()+'\n')
    def doc(self):
        doc = App.ActiveDocument
        if doc is None: raise ValueError('Open or create a FreeCAD document first.')
        self.sync_document()
        return doc
    def refresh(self, rebuild=True):
        self.items.clear()
        doc=App.ActiveDocument
        if doc:
            for o in components(doc):
                if rebuild:
                    if o.OpticalType=='Source': source_upgrade(o)
                    mirror_upgrade(o)
                    if o.OpticalType in APERTURES:
                        add_surface_properties(o)
                    geometry(o)
                item=QtWidgets.QListWidgetItem(f'{o.Order}: {o.Label}')
                item.setData(32,o.Name); self.items.addItem(item)
            if rebuild: doc.recompute()
    def select(self,item):
        doc=self.doc(); Gui.Selection.clearSelection(); Gui.Selection.addSelection(doc.Name,item.data(32))
    def add_one(self):
        doc=self.doc(); o=add(doc,self.kind.currentText()); clear(doc); self.records=[]; self.refresh()
        Gui.Selection.clearSelection(); Gui.Selection.addSelection(doc.Name,o.Name)
    def move_order(self, delta):
        doc=self.doc(); elems=components(doc)
        item=self.items.currentItem()
        selected=[o for o in Gui.Selection.getSelection() if o.Document.Name==doc.Name and 'OpticalType' in o.PropertiesList]
        name=selected[0].Name if len(selected)==1 else (item.data(32) if item else None)
        idx=next((i for i,o in enumerate(elems) if o.Name==name),None)
        if idx is None: raise ValueError('Select one optical component first.')
        target=idx+delta
        if target<0 or target>=len(elems): return
        if elems[idx].OpticalType=='Source' or elems[target].OpticalType=='Source':
            raise ValueError('Source must remain first.')
        elems[idx],elems[target]=elems[target],elems[idx]
        for i,o in enumerate(elems): o.Order=10*(i+1)
        clear(doc); self.records=[]; self.refresh()
        self.items.setCurrentRow(target)
        self.select(self.items.item(target))
    def remove(self):
        doc=self.doc(); selection=Gui.Selection.getSelection()
        for o in selection:
            if o.Document.Name==doc.Name and 'OpticalType' in o.PropertiesList: doc.removeObject(o.Name)
        clear(doc); self.records=[]; self.refresh()
    def mark_housing(self):
        doc = self.doc()
        selection = [obj for obj in Gui.Selection.getSelection()
                     if obj.Document == doc and hasattr(obj, 'Shape')
                     and 'OpticalType' not in obj.PropertiesList
                     and 'LaserCADResult' not in obj.PropertiesList]
        if not selection:
            raise ValueError('Select a CAD object with faces in the FreeCAD tree.')
        for obj in selection:
            add_surface_properties(obj)
            if 'StrayHousing' not in obj.PropertiesList:
                prop(obj, 'App::PropertyBool', 'StrayHousing', True)
            else:
                obj.StrayHousing = True
        doc.recompute()
        self.records = []
        self.output.setPlainText('Housing marked. Set its reflectance under Data → Optics.')

    def example(self):
        doc=App.newDocument(NAME)
        for kind in ['Source','Spherical mirror','Aperture','Detector']: add(doc,kind)
        self.sync_document(); self.refresh(); Gui.activeDocument().activeView().viewTop(); Gui.activeDocument().activeView().fitAll()
    def analyze(self):
        self.doc()
        if not self.records: raise ValueError('Run a simulation with a detector or power sampling plane first.')
        if self.analysis_window is not None: self.analysis_window.close()
        self.analysis_window=DetectorAnalysis(self,list(self.records)); self.analysis_window.show()
    def configure_sweep(self):
        elems=components(self.doc())
        if not elems or elems[0].OpticalType!='Source': raise ValueError('Add a Source first')
        src=elems[0]; source_upgrade(src)
        dialog=QtWidgets.QDialog(self); dialog.setWindowTitle('Frequency sweep (cm^-1)')
        layout=QtWidgets.QFormLayout(dialog)
        mode=QtWidgets.QComboBox(); mode.addItems(['Single / list','Sweep']); mode.setCurrentText(str(src.SpectrumMode)); layout.addRow('Spectrum mode',mode)
        fields=[]
        for name,label in [('SweepStart','Start (cm^-1)'),('SweepStop','Stop (cm^-1)'),('SweepStep','Step (cm^-1)')]:
            box=QtWidgets.QDoubleSpinBox(); box.setDecimals(6); box.setRange(0.000001,1e9); box.setValue(number(src,name)); layout.addRow(label,box); fields.append((name,box))
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel); buttons.accepted.connect(dialog.accept); buttons.rejected.connect(dialog.reject); layout.addRow(buttons)
        execute=getattr(dialog,'exec',None) or dialog.exec_
        if execute():
            vals=[box.value() for _,box in fields]
            spectral_points(mode.currentText(),str(src.Wavenumbers),number(src,'Wavenumber'),*vals)
            src.SpectrumMode=mode.currentText()
            for name,box in fields: setattr(src,name,box.value())
            src.Document.recompute()
    def simulate(self):
        doc=self.doc()
        elems=components(doc)
        if not elems or elems[0].OpticalType!='Source': raise ValueError('Add a Source first')
        src=elems[0]; source_upgrade(src)
        wns=spectral_points(str(src.SpectrumMode),str(src.Wavenumbers),number(src,'Wavenumber'),number(src,'SweepStart'),number(src,'SweepStop'),number(src,'SweepStep'))
        self.records=[]
        reports=[]
        records=[]
        stray_cutoff = self.stray_cutoff.value() if self.stray.isChecked() else None
        compact=self.summary_only.isChecked() and len(wns)>1
        progress=QtWidgets.QProgressDialog('Preparing spectral calculation','Cancel',0,len(wns),self)
        progress.setWindowModality(QtCore.Qt.ApplicationModal)
        progress.setMinimumDuration(0); progress.show()
        completed=[]
        try:
            for i,wn in enumerate(wns):
                progress.setLabelText(f'Calculating {wn:g} cm^-1 ({i+1}/{len(wns)})')
                progress.setValue(i)
                QtWidgets.QApplication.processEvents()
                if progress.wasCanceled(): break
                if App.ActiveDocument is None or App.ActiveDocument.Name!=doc.Name: break
                batch=[]
                reports.append(run(doc,self.res.value(),self.shown.value(),30.0,wn,draw=False,radiometric=self.mode.currentIndex()==1,show_gaussian_tails=self.tails.isChecked(),detector_data=batch,stray_cutoff=stray_cutoff))
                for r in batch:
                    r['power']=float(r['hits'][:,2].sum()); r['count']=len(r['hits'])
                    if compact and i!=0:
                        r['hits']=np.empty((0,3)); r['summary_only']=True
                records.extend(batch); completed.append(wn)
            cancelled=len(completed)<len(wns)
        finally:
            progress.close()
        if not completed:
            self.output.setPlainText('Sweep cancelled before any point completed.'); return
        wns=completed
        # Separate display grid, exactly limited to nominal diameter unless tails enabled.
        display_n = max(3, int(math.ceil(math.sqrt(self.shown.value()*4/math.pi))))
        run(doc,display_n,self.shown.value(),30.0,wns[0],draw=True,radiometric=self.mode.currentIndex()==1,show_gaussian_tails=self.tails.isChecked(),display_only=True,stray_cutoff=stray_cutoff)
        self.records=records
        self.output.setPlainText(('Sweep cancelled; partial results.\n' if cancelled else 'Sweep complete.\n')+'\n\n'.join(reports)+'\n\nPowerW is per spectral point. No diffraction. Radiometric mode uses bulk or single-layer coating Fresnel coefficients; lens and splitter remain idealized. Geometrical mode uses Reflectivity only.')
        self.refresh()

mw=Gui.getMainWindow()
old=mw.findChild(QtWidgets.QDockWidget,'LaserCADPrototypeDock')
if old is not None:
    if hasattr(old,'document_timer'): old.document_timer.stop()
    mw.removeDockWidget(old); old.close(); old.deleteLater()
lasercad_panel=Panel(mw)
try:
    area=QtCore.Qt.DockWidgetArea.RightDockWidgetArea
except AttributeError:
    area=QtCore.Qt.RightDockWidgetArea
mw.addDockWidget(area,lasercad_panel)
lasercad_panel.show()
