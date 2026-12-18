# LatticeRubikXR: Hand-Twisted Heterogeneous 3 x 3 x 3 Lattice Cube in WebXR, with FEniCSx Compression Testing

<p align="center">
  <img src="https://img.shields.io/badge/WebXR-Immersive%20VR%20%2B%20Passthrough%20AR-blue?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Three.js-r160-black?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Meta%20Quest-Hand%20Tracking-orange?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Interaction-Pinch%20%26%20Twist-purple?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Unit%20Cells-10%20Types-green?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Solver-FEniCSx%200.11-red?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/Export-STL%20%2F%20JSON-teal?style=for-the-badge"/>
  <img src="https://img.shields.io/badge/License-CC%20BY--NC%204.0-lightgrey?style=for-the-badge"/>
  <a href="https://doi.org/10.5281/zenodo.25393704"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25393704-blue?style=for-the-badge"/></a>
</p>

<p align="center">
  A single-file <b>WebXR app</b> that turns a <b>heterogeneous lattice</b> into a <b>Rubik's cube</b>:
  27 unit cells, each one of <b>10 types</b> (six strut lattices, three TPMS, and a void), arranged in a
  3 x 3 x 3 block that you twist layer by layer with your bare hands on a Meta Quest, in
  <b>full immersive VR</b> or in <b>passthrough AR</b> on your desk. Pinch a cell and slide to turn a
  layer, pinch just outside the cube to grab and turn it, pinch with both hands to scale it, and pinch a
  floating palette to paint cells with a new unit cell. Every arrangement you reach exports as an
  <b>STL</b> of the assembled lattice and a <b>JSON layout</b>, and a companion <b>FEniCSx</b> script
  reads that JSON, rebuilds the exact geometry as partial-volume voxels and runs a <b>compression test</b>
  that reports effective modulus, layer-by-layer strain and the von Mises field.
</p>

<img width="1647" height="910" alt="latice xr app" src="https://github.com/user-attachments/assets/a6d18f96-8521-4848-9c87-a223bf238339" />


---

## Pipeline at a Glance

| Stage | Tool | Output |
|---|---|---|
| Unit-cell library | JavaScript, in the page | 6 strut cells built from merged cylinders and node spheres; 3 TPMS cells meshed by marching tetrahedra; 1 void |
| Heterogeneous cube | three.js | 27 cells on a 3 x 3 x 3 grid, each painted with any of the 10 types, each turned by the twists it has been through |
| Interaction | WebXR Hand Input + Pointer Events | Hand pinch-and-slide twists in VR/AR, mouse drag-to-twist on desktop |
| Design export | `STLExporter`, JSON | `lattice_rubik_<size>mm.stl` (mesh) and `lattice_rubik_layout.json` (type and rotation of every cell) |
| Voxel model | Python + NumPy | Partial-volume voxel grid: solid fraction per voxel from 4 x 4 x 4 samples |
| Compression analysis | FEniCSx (`dolfinx` >= 0.10) | Linear-elastic platen compression: E_eff, reaction force, layer strains, von Mises |
| Post-processing | ParaView, Matplotlib | `result.pvd`, `cell_fields.pvd`, `stress.png`, `summary.json`, `layer_strains.csv` |
| Hosting | Netlify (or localhost via USB) | HTTPS link that opens in the Meta Quest Browser |

---

## Read This First: What This Project Gives You, and What It Does Not

This is a **design-and-interaction tool** for heterogeneous lattices plus a **first-pass stiffness
check**. The headset app does not run any mechanics; the FEniCSx script is a linear-elastic model.

| This project gives you | This project does NOT give you |
|---|---|
| A hand-twistable 3 x 3 x 3 lattice cube in a Quest headset, in immersive VR or passthrough AR | A native Quest app (it runs in the Meta Quest Browser) |
| 10 unit cells you can mix freely, with a global relative-density slider | Per-cell density or per-cell strut radius (one density for the whole cube) |
| Rubik mechanics: 90-degree layer turns, shuffle, undo, solve, reset, explode | A Rubik solver: `Solve` replays your own move history in reverse |
| STL of the assembled lattice at a chosen cell size | A watertight, print-ready solid: cells are separate overlapping meshes; remesh/boolean-union before printing or meshing |
| A JSON layout with the type and rotation of every cell | Mechanics inside the headset (stress is computed offline by the FEniCSx script) |
| Linear-elastic compression in FEniCSx: E_eff, reaction force, layer strains, von Mises field | Buckling, plateau stress, densification, plasticity or fracture |
| Validated voxel volumes and a mesh-convergence check | Measured material data: the default `Es = 2000 MPa`, `nu = 0.35` is an assumed photopolymer resin |

---

## The Unit-Cell Library

All cells occupy [-0.5, 0.5]^3 in cell units; `m` is the relative-density / thickness slider (0.5 to 1.6,
default 1.0). The same definitions are used by the app and by the compression script.

| Type | Family | Definition |
|---|---|---|
| Simple cubic (SC) | Strut | The 12 cube edges |
| BCC | Strut | The 8 corners joined to the centre |
| BCCZ | Strut | BCC plus the 4 vertical (y) edges |
| FCC | Strut | The 12 face diagonals |
| Octet truss | Strut | FCC face diagonals plus the 12 octahedron edges between face centres |
| Diamond (strut) | Strut | 4 tetrahedral sites, each bonded to its 4 FCC neighbours |
| Gyroid (sheet) | TPMS | Sheet \|f\| <= 0.32 m, f = sin X cos Y + sin Y cos Z + sin Z cos X |
| Schwarz-P (solid) | TPMS | Network f <= (m - 1) x 1.6, f = cos X + cos Y + cos Z |
| Diamond TPMS (sheet) | TPMS | Sheet \|f\| <= 0.30 m, Schwarz-D level-set |
| Void | Empty | No material (only the cell outline is drawn) |

Strut radius is `0.045 m` cell units, with node spheres of `1.15 r` (so struts are 0.9 mm thick in a
10 mm cell at `m = 1`). X, Y, Z = 2 pi x, 2 pi y, 2 pi z (one period per cell).

At `m = 1`, the solid volume fractions (Monte-Carlo, 400,000 points) are 1.8 % for SC, 4.0 % for BCC,
9.3 % for the octet truss and 20.5 % for the gyroid sheet. The default lattices are deliberately
slender; raise `m` for denser, more printable cells.

---

## How the App Works

### Building the cells

Strut cells are merged `CylinderGeometry` struts plus `SphereGeometry` nodes, one `BufferGeometry` per
cell type. TPMS cells are meshed by **marching tetrahedra** on a 22^3 grid per cell (6 tetrahedra per
grid cube, a consistent face diagonal, so the surface is watertight). A sheet TPMS is meshed as **two
separate offset surfaces**, f = +t and f = -t, rather than one field f^2 - t^2: the single-field form
aliases into rows of holes wherever the sheet is thinner than about 1.5 grid cells. Triangle winding
comes from which tetrahedron vertices are solid, and normals from the field gradient. Geometries are
cached per (type, density) and shared by all 27 cells, so painting is instant.

### Rubik mechanics

Each cell keeps an integer coordinate in {-1, 0, 1}^3. A twist collects the 9 cells of one layer under
a temporary pivot, eases it through 90 degrees in 0.3 s, then re-attaches every cell to the cube and
**snaps** it: its position is rounded to the grid and its rotation matrix to integers, so no
floating-point drift builds up however long you play. Twists queue, so fast input is never lost.

| Action | Effect |
|---|---|
| Shuffle | 20 random layer turns (no immediate reversals), played at 2.6x speed |
| Undo | Reverses the last recorded turn |
| Solve | Replays the whole move history in reverse |
| Reset | Puts every cell home and unrotated instantly, clearing the history |
| Explode | Spreads the cells apart (spacing 1 to 2 cell sizes) to reach the hidden centre cell; applied only between twists so snapping stays exact |

Cells really rotate with their layer, so an anisotropic cell (BCCZ) changes orientation after a twist,
and that orientation is written to the JSON layout and used by the compression script.

### From a slide to a twist

The face you touch gives the normal **n**, your slide gives the drag **d** (projected onto the face and
snapped to its dominant axis). The turn axis is **n x d**, the layer is the touched cell's coordinate on
that axis, and the sign of **n x d** gives the direction, so the face surface always moves the way your
hand moved, as on a real cube. A slide of 0.45 cell (about 2.7 cm at the default size) triggers in XR;
0.35 cell on desktop.

### Layout presets

| Preset | Layout |
|---|---|
| Graded | Octet (bottom) -> BCC (middle) -> SC (top) |
| Core-shell | Gyroid centre cell inside an octet shell |
| Checker | BCC and gyroid on alternating cells |
| Sandwich | Diamond-TPMS skins, BCC core |
| Uniform | Every cell the current paint type |
| Random | Any type except void |

---

## Interaction Model

### Hand gestures (no controllers)

| Gesture | Effect |
|---|---|
| Pinch on a cell of the cube, slide 2-3 cm sideways, release | Turn that layer 90 degrees in the slide direction |
| Pinch just outside the cube (within 0.9 cell of its surface) | Grab, move and turn the whole cube |
| Pinch outside with both hands | Pull apart / together to scale (cell size 1.5 cm to 35 cm) |
| Pinch a palette tile | Choose a tool: a unit cell (then pinch cells to paint them), or Twist |
| Hover | The cell under your pinch point lights up with an orange outline |

The pinch is the Quest's own system pinch (WebXR `selectstart` / `selectend`), and the pinch point is
the midpoint of the thumb and index fingertips. Hand joints are drawn as small spheres, which matters
in immersive VR where you cannot see your real hands.

### Floating palette

A 3 x 5 grid of 5 cm tiles stands about 27 cm to the left of the cube, facing you. A tile triggers when
your pinch point is within 3.5 cm of its centre; the active tool has an orange border.

| Tiles | Effect |
|---|---|
| SC, BCC, BCCZ, FCC, Octet, Diamond, Gyroid, Schwarz-P, D-TPMS, Void | Paint tool for that unit cell |
| Twist | Back to twisting layers |
| Shuffle / Undo / Solve | As in the table above |
| Explode | Toggle the cell spacing between 1.0 and 1.7 |

### Controllers (optional)

| Control | Effect |
|---|---|
| Trigger | Same as a pinch, at the controller's grip position (twist, grab, paint, press tiles) |
| Both triggers outside the cube | Scale |

### Desktop

| Control | Effect |
|---|---|
| Drag on a cell face | Twist that layer |
| Drag on empty space / scroll | Orbit / zoom |
| Unit-cell buttons, then click a cell | Paint it |
| Presets, Shuffle, Undo, Solve, Reset | As above |
| Explode slider | Cell spacing 1.0 to 2.0 |
| Density slider | Relative density / thickness, 0.5 to 1.6 (rebuilds all cells) |
| Cell size, `STL (mesh)`, `JSON (layout)` | Export the current cube |

---

## VR and AR Sessions

The page shows two buttons; both request `local-floor` and `hand-tracking` as optional features.

| Button | Session | What you see |
|---|---|---|
| `ENTER VR` | `immersive-vr` | A dark virtual studio: gradient sky, 6 m floor disc with a polar grid, and a pedestal under the cube |
| `START AR` | `immersive-ar` | Your real room through passthrough, with the cube and palette floating in it |

On entry the cube is placed 0.45 m in front of you and 0.18 m below eye height, tilted so three faces
are visible, at a cell size of 6 cm (the whole cube is about 18 cm). Leaving the session restores the
desktop view.

---

## Exported Files

### `lattice_rubik_<size>mm.stl`

Binary STL of every non-void cell, at the cell size you set (default 10 mm), with the cells at their
current orientation and without the explode gap. Cells are separate overlapping meshes: run a boolean
union or remesh (Altair Inspire, nTop, Blender, `pymeshlab`) before printing or volume meshing.

### `lattice_rubik_layout.json`

```json
{
  "grid": [3, 3, 3],
  "cell_size_mm": 10,
  "relative_density": 1,
  "note": "y is vertical; i,j,k = x,y,z index 0..2",
  "cells": [
    { "i": 0, "j": 0, "k": 0, "type": "octet", "name": "Octet truss", "quaternion_xyzw": [0, 0, 0, 1] }
  ]
}
```

`type` is one of `sc, bcc, bccz, fcc, octet, diamond, gyroid, schwarzP, tpmsD, void`; `quaternion_xyzw`
is the cell's rotation from all the twists it has been through.

---

## Compression Testing with FEniCSx

`tools/lattice_compression_fenicsx.py` reads the JSON layout and runs a uniaxial compression test along
y (vertical in the app).

### Model

| Item | Value |
|---|---|
| Geometry | Same unit-cell definitions as the app, each cell rotated by its quaternion |
| Voxels | `--vox` per cell edge (default 32); each voxel sampled at 4 x 4 x 4 points, solid fraction phi in [0, 1] |
| Mesh | Linear hexahedra (Q1) on every voxel with phi > 0, built directly with `dolfinx.mesh.create_mesh` |
| Connectivity | Only the largest face-connected solid piece touching both platens is kept; loose fragments are reported and dropped |
| Material | Isotropic linear elastic, stiffness scaled by phi per voxel; defaults `Es = 2000 MPa`, `nu = 0.35` (assumed resin) |
| Boundary conditions | `bonded` (default): bottom fixed, top displaced by -strain x H, no lateral slip. `frictionless`: only u_y prescribed, rigid motions pinned |
| Solver | CG + GAMG with the 6 rigid-body modes as near-nullspace (`--direct` for MUMPS) |
| Outputs | Reaction force by virtual work on the top face; E_eff = (F / A) / strain; strain of each layer from the mean u_y on the planes y = a and 2a; von Mises of the stress in the solid |

Partial-volume voxels are what make the slender default struts usable. With an on/off voxel rule the
strut volume swung by up to +/- 30 % between resolutions (stair-stepping at 2-4 voxels per strut);
with solid fractions it converges to the exact volume.

### Verification

| Check | Result |
|---|---|
| Fully solid block (bonded platens) | E_eff / Es = 1.095 (slightly above 1 because the bonded platens stop lateral bulging) |
| Voxel volume vs. Monte-Carlo, vox 16 / 24 / 32 / 48 | SC 1.66 / 1.85 / 1.94 / 1.85 % (exact 1.8 %); BCC 3.87 / 3.88 / 4.19 / 4.08 % (4.02 %); gyroid 20.5 / 20.8 / 20.7 / 20.7 % (20.5 %) |
| Mesh convergence, graded preset, vox 16 / 24 / 32 | E_eff = 10.33 / 9.54 / 10.06 MPa (within ~8 %) |
| Layer strains, graded preset (octet / BCC / SC), vox 32 | 0.33 % / 2.04 % / 0.62 % at 1 % applied: bending-dominated BCC is softest, stretch-dominated octet stiffest |

### Example run (`examples/example_layout.json`)

A mixed cube (octet and FCC bottom; BCC, BCCZ and gyroid middle, with two BCCZ cells turned 90 degrees by
a twist; gyroid and diamond-TPMS top), `--vox 24`, `Es = 2000 MPa`, bonded platens, 1 % strain:

| Quantity | Value |
|---|---|
| Relative density | 0.120 |
| Degrees of freedom | 429,564 |
| Reaction force | 192.9 N |
| E_eff | 21.4 MPa (0.0107 Es) |
| Layer strain: bottom / middle / top | 0.88 % / 1.94 % / 0.18 % |
| Solve | 80 CG iterations, ~47 s on 2 CPU cores |

<img alt="example_compression_result" src="examples/example_run/stress.png" />

---

## Repository Structure

```
lattice-rubik-xr/
|
|-- netlify.toml                         # publish = "site"
|-- README.md                            # This file
|
|-- site/                                # Host this whole folder
|   |-- index.html                       # The whole app: unit cells, cube, desktop UI, VR/AR, hands, export
|
|-- tools/
|   |-- lattice_compression_fenicsx.py   # JSON layout -> voxel model -> FEniCSx compression test
|
|-- examples/
|   |-- example_layout.json              # A mixed, partly twisted layout in the app's export format
|   |-- example_run/
|   |   |-- summary.json                 # E_eff, force, density, layer strains, solver stats
|   |   |-- layer_strains.csv
|   |   |-- stress.png                   # Peak von Mises through the depth + strain per layer
|
|-- docs/
|   |-- lattice_rubik_screenshot.png
```

---

## How to Run

### Requirements

- A Meta Quest headset with hand tracking enabled (Settings > Movement tracking > Hand tracking)
- Internet on first load: three.js r160 is loaded from `cdn.jsdelivr.net`
- Any static host reachable over **HTTPS** (Netlify), or `localhost` via USB
- For the compression test: FEniCSx (`dolfinx` 0.10 or newer, tested on 0.11), `scipy`, `matplotlib`;
  ParaView 5.11+ optional

### Step 1 - Preview on your PC

```bash
cd site
python -m http.server 8787
```

Open `http://localhost:8787`. Opening `index.html` directly also works on the desktop.

### Step 2 - Host the site

- **Netlify Drop (easiest):** log in at https://app.netlify.com first, then drag the `site` folder
  (or the whole repository, which `netlify.toml` points at `site`) onto https://app.netlify.com/drop.
  Unclaimed anonymous drops are password-protected and later deleted, so stay logged in.
  To update, drag the new folder onto your site's **Deploys** tab to keep the same link.
- **USB, no upload:** keep the local server running, enable developer mode on the Quest, run
  `adb reverse tcp:8787 tcp:8787`, and open `http://localhost:8787` in the Quest Browser.

### Step 3 - Enter VR or AR on the Meta Quest

Open the HTTPS link in the **Meta Quest Browser** (not inside another app's preview), tap
**ENTER VR** or **START AR**, accept the hand-tracking prompt, put the controllers down, and pinch.

### Step 4 - Design and export

Paint cells, twist, then press **JSON (layout)** (and **STL (mesh)** if you want the geometry) on the
desktop page.

### Step 5 - Run the compression test

```bash
mamba create -n fenicsx -c conda-forge fenics-dolfinx mpich scipy matplotlib
mamba activate fenicsx
python tools/lattice_compression_fenicsx.py --layout lattice_rubik_layout.json
```

| Option | Meaning | Default |
|---|---|---|
| `--layout` | JSON from the app (omit for the built-in graded demo) | graded demo |
| `--vox` | Voxels per cell edge | 32 |
| `--Es`, `--nu` | Base-material modulus (MPa) and Poisson ratio | 2000, 0.35 |
| `--strain` | Applied compressive strain | 0.01 |
| `--bc` | `bonded` or `frictionless` platens | bonded |
| `--density` | Override the app's density slider | from JSON |
| `--cell-mm` | Override the cell size | from JSON |
| `--direct` | MUMPS direct solver instead of CG + GAMG | off |
| `--out` | Output folder | `compression_results` |

On Windows, use WSL2 (Ubuntu) or the official dolfinx Docker image.

### Step 6 - Look at the results

Open `result.pvd` in ParaView, apply **Warp By Vector** (`displacement_mm`) to see the deformation, and
open `cell_fields.pvd` to colour by `von_Mises_MPa` or `solid_fraction`. Threshold `solid_fraction`
at 0.5 to see the lattice itself.

---

## Common Errors and Fixes

| Symptom | Cause | Fix |
|---|---|---|
| `Access to the feature "xr" is disallowed by permissions policy` | The page is shown inside another page (a chat or file preview, an iframe) | Open the link directly in its own Meta Quest Browser tab |
| `ENTER VR - not supported` / `START AR - not supported` | Desktop browser without a headset, or `http://` on a LAN address | Use the HTTPS link (or `localhost` via USB) in the Meta Quest Browser |
| Netlify asks for a password | Dropped without being logged in | Log in and claim the site, or drop again while logged in |
| Hands not shown | Hand tracking off, or controllers still held | Enable hand tracking; put the controllers down |
| The whole cube moves instead of a layer | The pinch started outside the cube | Start the pinch on a cell (it lights up orange); scale the cube up to make cells bigger |
| Pinching paints instead of twisting | A unit-cell tile is the active tool | Pinch the `Twist` tile |
| Twists too easy / too hard to trigger | Slide threshold does not suit you | Change `.45*spacing` in `onHold` (XR) or `0.35*spacing` in `pointermove` (desktop) |
| Centre cell cannot be reached | It is hidden by the 26 others | Explode the cube (slider or palette tile) |
| STL fails to slice or mesh | Cells are separate, overlapping meshes | Boolean-union / remesh first |
| `No solid path connects the two platens` | A full layer of voids, or no load path | Change the layout; voids cannot carry load |
| Solver does not converge | Very thin or nearly disconnected regions | Run with `--direct`, raise `--vox` or `--density` |
| `ModuleNotFoundError: scipy` | Environment without SciPy | `mamba install -c conda-forge scipy` |

---

## Extending the Project

| Extension | What to change |
|---|---|
| A new unit cell | Add it to `TYPES` and `STRUTS` (strut) or `FIELDS` (TPMS) in `site/index.html`, and to `strut_pairs` / `is_solid` in the script |
| Strut thickness | `0.045*density` in `getGeometry` (app) and `r = 0.045 * m` in `is_solid` (script) |
| TPMS mesh detail | The grid size `22` in `getGeometry` |
| A larger cube (4 x 4 x 4) | Loop bounds and `spacing+.5` extents in the app; `3 * vox` in the script |
| Cube size and position in XR | `placeInFront()` (scale 0.06, 0.45 m ahead) |
| Twist speed | `dur: 0.3/speed` in `enqueue` |
| Material for the FE test | `--Es`, `--nu` |
| Beyond linear elasticity | Replace the linear solve with `NonlinearProblem` + a neo-Hookean energy (polymers) or J2 plasticity (metals), stepping the platen to 30 % strain |
| Faster design loops | Homogenise each cell type once (6 periodic load cases) and solve the cube with 27 anisotropic tensors |

---

## Citation

If you use or adapt this project, please cite it as:

```bibtex
@software{mishra_2026_latticerubikxr,
  author    = {Mishra, A.},
  title     = {LatticeRubikXR: Hand-Twisted Heterogeneous 3 x 3 x 3 Lattice Cube in WebXR, with FEniCSx Compression Testing},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25393704},
  url       = {https://doi.org/10.5281/zenodo.25393704}
}
```

> Mishra, A. (2026). *LatticeRubikXR: Hand-Twisted Heterogeneous 3 x 3 x 3 Lattice Cube in WebXR, with FEniCSx Compression Testing* [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25393704

---

## Author

**akshansh11**
GitHub: https://github.com/akshansh11

---

## License

<p align="center">
  <a rel="license" href="http://creativecommons.org/licenses/by-nc/4.0/">
    <img alt="Creative Commons Licence" style="border-width:0; margin: 12px 0;"
      src="https://licensebuttons.net/l/by-nc/4.0/88x31.png"/>
  </a>
  <br/>
  <a rel="license" href="http://creativecommons.org/licenses/by-nc/4.0/">
    Creative Commons Attribution-NonCommercial 4.0 International License
  </a>
</p>

This work is licensed under a **Creative Commons Attribution-NonCommercial 4.0 International License**.
three.js, loaded from the jsDelivr CDN, keeps its own MIT license.

You are free to:
- **Share** - copy and redistribute the material in any medium or format
- **Adapt** - remix, transform, and build upon the material

Under the following terms:
- **Attribution** - You must give appropriate credit to akshansh11 and link to this repository
- **NonCommercial** - You may not use the material for commercial purposes

Copyright (c) 2026 akshansh11. All rights reserved for commercial use.
