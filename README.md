# LaserCAD GUI v0.4.5

A FreeCAD GUI script for sequential geometric ray tracing. It adds a dock panel for arranging optics, tracing rays, and examining detector power and irradiance over one or more wavenumbers.

## Run in FreeCAD

1. Extract the release ZIP anywhere you have read access and open the FreeCAD desktop app.
2. Open **View → Panels → Python console**. Check that `import numpy` succeeds there. For detector plots and exports, also check `from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg`.
3. If dependencies are missing, install them into the Python environment used by your FreeCAD distribution. When that environment exposes a matching, pip-enabled interpreter, run `python -m pip install -r requirements.txt` from the extracted folder using that interpreter. FreeCAD packages that manage their own Python dependencies may require their distribution's package manager. Use the Qt/PySide binding supplied by FreeCAD.
4. In the FreeCAD Python console, run the following. Choose the extracted `lasercad_gui_v0_4_5.py` when prompted.

   ```python
   import FreeCADGui as Gui
   try:
       from PySide import QtWidgets
   except ImportError:
       try:
           from PySide6 import QtWidgets
       except ImportError:
           from PySide2 import QtWidgets

   import runpy
   script, _ = QtWidgets.QFileDialog.getOpenFileName(
       Gui.getMainWindow(), "Open LaserCAD GUI", "", "Python files (*.py)"
   )
   if script:
       runpy.run_path(script)
   ```

The same file-picker workflow applies on macOS, Windows, and Linux. It requires FreeCAD's desktop Python environment, including `FreeCADGui` and `Part`. The ray engine is self-contained and requires no separate LaserCAD checkout.

## Trace and export

- Select **Create example attenuator (new document)**, then **Run simulation**. For your own layout, add one **Source** first and place an absorbing **Detector** last. Use **Power sampling plane** for intermediate readings.
- Edit **Placement**, **Order**, and **Optics** in FreeCAD's Data properties. Changing placement does not change ray-tracing order.
- Select **Radiometric Fresnel** to use the selected mirror coating model. In **Geometrical** mode, mirrors use the scalar **Reflectivity** property. Filters accept a constant transmission, optical density, or a spectral table of `wavenumber:transmission` pairs separated by semicolons.
- Use **Configure frequency sweep** for a range in cm⁻¹. **Detector analysis (last run)** provides spatial maps, traces and CSV/PNG exports. With sweep power-only storage enabled, only the first spectral point retains spatial data.
- Export dialogs start in your home directory by default. To choose another existing folder, set the `LASERCAD_GUI_EXPORT_DIR` environment variable before launching FreeCAD, or set it in FreeCAD's Python console before exporting. A missing directory falls back to your home directory. You can choose a different destination in every dialog.

## Aperture and housing reflections

1. Open your optical layout and click **Refresh geometry / list** to add the new properties to existing apertures.
2. Select your finished housing solid or shell in the FreeCAD tree and click **Mark selected CAD objects as housing**. Select the final shape once, rather than both a Part Design body and its intermediate features. To exclude an object, turn off **Stray Housing** under **Data → Optics**.
3. On each aperture or marked housing object, set **Specular Reflectance** under **Data → Optics**. The default `0.01` means 1% reflected and 99% absorbed. To use a measured spectrum, fill **Reflectance Spectrum** with pairs such as `400:0.008; 1000:0.010; 4000:0.012`. The numbers after each colon are reflectance fractions. These example values are illustrative. The model interpolates between samples and rejects wavenumbers outside the table. The spectrum overrides the constant while the field is populated.
4. Enable **Trace aperture and housing reflections** and run the simulation. The purple segments show sampled stray paths. The report lists power absorbed and reflected by each surface, power returned through the nominal source diameter, and power that escaped or was left untraced.

**Stray cutoff** defaults to **0.1%** of the original source power at each wavenumber. The tracer checks the combined power of each generation of reflected rays before following it. With 1 W input, it stops following a generation below 1 mW and reports that power as below cutoff. Set the cutoff to zero to trace all positive-power generations up to the 50-step safety limit.

Housing surfaces are opaque and specular. They interact with aperture-generated stray rays and apply one material per marked object. The primary beam still follows the optical sequence, and the stray tracer follows intersections with apertures and marked housing only. Other optics do not redirect or absorb the secondary rays. Returned power is measured on the source plane within its nominal radius. The sampled purple display and the full calculation use separate ray grids.

## Model limits

Results follow a fixed optical sequence. The model omits diffraction and interference between rays. Irradiance is ray power averaged over histogram bins, and source power is specified per spectral point. Lenses and beam splitters use idealized models. Filters use scalar transmission without refraction, and spectral tables reject out-of-range values. The default dielectric overcoats are illustrative single-layer models. Use measured or manufacturer data where accuracy matters.

The script cites [Ordal et al., *Applied Optics* 24, 4493–4499 (1985)](https://doi.org/10.1364/AO.24.004493) for bulk-metal Drude parameters. No manufacturer spectra or FreeCAD documents are included.

## License

This GUI release uses the [MIT license](LICENSE). The separate [upstream LaserCAD project](https://github.com/klee-mens/LaserCAD) publishes its own [MIT license](https://github.com/klee-mens/LaserCAD/blob/main/LICENSE). Its source and FreeCAD are external to this package.
