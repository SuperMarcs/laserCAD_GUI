# LaserCAD GUI v0.4.4

A FreeCAD GUI script for sequential geometric ray tracing. It adds a dock panel for arranging optics, tracing rays, and examining detector power and irradiance over one or more wavenumbers.

## Run in FreeCAD

1. Extract the release ZIP anywhere you have read access and open the FreeCAD desktop app.
2. Open **View → Panels → Python console**. Check that `import numpy` succeeds there. For detector plots and exports, also check `from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg`.
3. If dependencies are missing, install them into the Python environment used by your FreeCAD distribution. When that environment exposes a matching, pip-enabled interpreter, run `python -m pip install -r requirements.txt` from the extracted folder using that interpreter. FreeCAD packages that manage their own Python dependencies may require their distribution's package manager. Use the Qt/PySide binding supplied by FreeCAD.
4. In the FreeCAD Python console, run the following. Choose the extracted `lasercad_gui_v0_4_4.py` when prompted.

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

## Model limits

Results follow a fixed optical sequence. The model omits diffraction and interference between rays. Irradiance is ray power averaged over histogram bins, and source power is specified per spectral point. Lenses and beam splitters use idealized models. Filters use scalar transmission without refraction, and spectral tables reject out-of-range values. The default dielectric overcoats are illustrative single-layer models. Use measured or manufacturer data where accuracy matters.

The script cites [Ordal et al., *Applied Optics* 24, 4493–4499 (1985)](https://doi.org/10.1364/AO.24.004493) for bulk-metal Drude parameters. No manufacturer spectra or FreeCAD documents are included.

## License

This GUI release uses the [MIT license](LICENSE). The separate [upstream LaserCAD project](https://github.com/klee-mens/LaserCAD) publishes its own [MIT license](https://github.com/klee-mens/LaserCAD/blob/main/LICENSE). Its source and FreeCAD are external to this package.
