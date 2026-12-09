# Changelog

## v0.4.5

- Adds optional specular stray-ray tracing from circular and rectangular apertures into selected CAD housing shapes.
- Adds per-object constant or spectral reflectance with opaque absorption and a default of 1% reflectance.
- Adds an adjustable cutoff measured against original source power, defaulting to 0.1%, and reports returned, absorbed, escaped, and untraced power.

## v0.4.4

- Packages the supplied FreeCAD GUI source, including bulk-metal mirror presets, configurable dielectric overcoats, and constant, optical-density, and tabulated filter transmission.
- Adds `LASERCAD_GUI_EXPORT_DIR` for the CSV and PNG save dialogs. The default starting folder is the current user's home directory.
- Adds FreeCAD startup instructions, Python requirements, ignore rules for local files and common exports, and license information.
