# Chainring design

`chainring/profiles.py` is the shared numerical power optimizer. The notebook and CAD command both use its `optimize_power` function. The notebook also retains the symbolic derivations, earlier tension-floor example, and harmonic comparison.

## Run the notebook and generate CAD

From this directory with Python 3.12:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[cad,notebook]'
jupyter lab chainring-optimization.ipynb
```

Generate STEP and roller-center CSV files for the four power profiles:

```sh
python -m chainring.cad
```

To load them into OCP CAD Viewer, start the viewer in one terminal and send models from another terminal, both with the project virtual environment active:

```sh
python -m ocp_viewer --host 127.0.0.1 --port 3939
```

```sh
python -m chainring.cad --show --port 3939
```

Open `http://127.0.0.1:3939/viewer` in a browser on the machine running the viewer. For the Codex VM, use Chrome inside its Desktop panel. The VS Code OCP CAD Viewer extension can also import the exported STEP files.

## Geometry assumptions

The generator walks the optimized outline using 12.7 mm **chords** and solves for a small uniform scale adjustment so the 48th chord closes at the first roller. The CSV contains all 48 centers. The original convex optimum has sharp corners and needs about 1.5% scaling. The other three cases need less than 0.03%. The notebook reports the original continuous-profile power model before CAD pitch closure.

Each tooth has cubic Bézier flanks tangent to the circular tip and adjacent roller seats. The circular roller pockets retain their pitch positions and radius. Defaults inspired by the reference photo are 4.0 mm pocket radius, 1.0 mm tip radius, 3.4 mm height above the roller chord and 1.8 mm plate thickness. The bore is a 70 mm placeholder, or 55 mm for the narrow convex optimum. These choices can be changed using the options shown by `python -m chainring.cad --help`.

The 48-tooth count and 12.7 mm chain pitch are design inputs. Exact Shimano 105 tooth flanks, shift ramps and pins, mounting pattern, tooth thickness and chamfers require a specific reference ring or dimensional drawing. Chain engagement and derailleur clearance still need verification. The STEP models are development geometry.

## Engineering drawings

After generating CAD, create the dimensioned PDF and a PNG of the first sheet:

```sh
python -m chainring.drawings cad-output/tight-48t.step cad-output/smooth-48t.step cad-output/rounded-48t.step cad-output/convex-48t.step --output cad-output/engineering-drawings.pdf --png cad-output/tight-drawing.png
```

The drawing module reads the STEP solids and corresponding roller-center CSVs. It uses Open CASCADE geometry for dimensions and Matplotlib for PDF and PNG output.

### Axial tooth roundover and five-bolt mounting

The Open CASCADE rim fillet defaults to R0.6 mm on both outer edges of the 1.8 mm plate. It rounds the tooth edges through the thickness and leaves the mid-plane tooth outline and roller-center pitch as designed.

The tight, smooth, and rounded profiles use a provisional five-hole pattern with Ø10 mm clearance holes at 72° on a Ø110 mm bolt circle. The first hole defaults to +Y. These settings target a five-bolt 110 BCD spider. Verify the spider diameter, hardware clearances, chainline and clocking for the specific Alba M30 crank. The fastener seats and the prototype center bore are not matched to measured hardware. The narrow convex comparison profile is exported without bolt holes because the 110 mm circle extends outside its rim.

The dimensions can be varied with `--edge-radius`, `--bolt-circle`, `--bolt-diameter` and `--bolt-clock`. The drawing sheets use build123d hidden-line projection for top, edge and isometric views. The STEP parts can also be viewed in the VM's native FreeCAD application without browser WebGL.

### Axial taper and lightening windows

The tooth tip has a separate local axial taper in addition to the rim roundover. A symmetric Bézier ramp starts 0.4 mm outside each roller chord and narrows the nominal 1.8 mm plate to 0.45 mm at the radial tip. The root pitch and roller centers are retained. Set `--tip-thickness 0` to omit the taper.

The three five-bolt profiles have five rounded through-windows between their spokes. The window outer edges adapt to the available rim width. The generator checks clearances to the tooth outline and bolt holes. Use `--solid-web` for a blank without windows. The narrow comparison profile retains its unmounted solid web. These are prototype cutouts based on the reference silhouette. The web, bolt seats and teeth have not been structurally or dynamically validated.

## Matched 50/34 prototype

Run `python -m chainring.pair` to build the 50T outer and 34T inner rings in `pair-output/`. The optimized power model is shared with the notebook, with the pitch perimeter recomputed for each tooth count. The 50T ring has one five-lobed center opening and five inward bolt tabs, based on the single-ring reference photo. The 34T ring uses a narrow web around one scalloped opening, with inward bolt pads and a broader curvature range. The opening is constrained to retain material around the shared 110 mm five-bolt circle. The first bolt is at 270° from +X on both models.

Both parts retain the tapered tooth form and nominal Ø10 bolt holes. The model exports separate coaxial solids at the same local Z datum. It does not specify their installed axial spacing or shift timing. Clearance, shift ramps, bolt seating, chain engagement and structural performance require verification against the actual crank and chain before manufacture.

Regenerate the PDF from the pair with `python -m chainring.drawings pair-output/outer-50t.step pair-output/inner-34t.step --output pair-output/engineering-drawings.pdf`.


The [Praxis chainring guide](https://praxiscycles.com/wp-content/uploads/2023-ALL-CHAINRING-GUIDE-REVN.pdf#page=7) shows the five-arm 110 mm BCD pattern. The [Praxis road 2× bolt kit](https://praxiscycles.com/product/chainring-bolts/) specifies M8.5 × 0.75 threads. The crank's [integrated-spider manual](https://praxiscycles.com/wp-content/uploads/M30-ROAD-CRANK-NON-DM110-DIGITAL-REVF.pdf) covers the non-direct-mount interface. The Ø10 mm through-holes in this project are provisional, and exact hardware seat and stack dimensions require measurement.
