# Custom geometry: working notes

Branch `feat/custom-geometry` (from `main`). Goal: any device outline (family
machine, crypt, a shape drawn in napari), plus notebooks for the dual channel,
family device and crypt.

## Round cells: the question (2026-12-07; answered in "Round cells: findings")

**1. Cells in the family machine and crypt turn into spheres.** The user
watched the step 3 movies (`outputs/custom_geometry/*/movie.mp4`) and doesn't
think these geometries are modelled well. In the crypt at frame 88, almost
all 89 cells are round blobs about 1 µm long (width 1 µm); only a few near
the opening are rods. Real cells shouldn't look like this, and they would
teach a segmentation model the wrong shapes. Leads to check, in order:

- **Is it ours or SyMBac's?** Run the same cells in SyMBac's own wide box
  (`box_creator`, e.g. the live-microcolony example) at the same crowding. If
  they also go round, it's SyMBac's cell physics under pressure, not the
  polygon geometry.
- **Squashing vs never growing.** Lengths drop below half the division length
  (1.5 µm), so cells are being compressed, not just stalled. Check
  `get_continuous_length` against segment count over a cell's life, and
  whether division keeps cutting already-short cells.
- **Growth vs compression.** Growth is scaled by compression^4
  (`simulation.py`, `cell_growth_rate_updater`), so packed cells stop
  growing. Try turning that off, or softening it, in a test run.
- **Pressure.** Compare a wider crypt opening (e.g. 3 µm) and a smaller crypt.
  If the round cells go away, it's pressure building up behind a narrow exit.
- **Our boundary code.** Rule out the polygon walls: count how often
  `positions_within_bounds` rejects moves and how often `cell_out_of_bounds`
  removes cells, compared with a plain trench. (`project_body_inside_bounds`
  only runs in the "velocity" and "impulse" Brownian modes, not the default
  "teleport".)
- **How we draw them.** The inspection movie draws each segment as a circle,
  so a 1 µm cell is a few overlapping circles. Check one cell's segment
  positions to be sure it really is that short and not a drawing artefact.

Don't start rendering (step 4) until this is understood.

## Round cells: findings (2026-12-08)

- **What "round" was.** In the 2026-12-07 crypt run each round cell was a
  collapsed chain: neighbouring segment centres 0.001 µm apart (normal 0.125),
  first-to-last segment 0.08 µm. The collapse spread with crowding (15% of
  cells at frame 15, ~80% from frame 75). The oldest cell kept gaining
  segments (17 to 23) at a fixed 1.1 µm length. The family machine in the same
  code had 0% collapse, so the polygon walls are not the cause.
- **Cause: the test cells, not the device.** Those runs used stubby cells
  (1.0 µm wide, dividing at 3 µm). With SyMBac's E. coli settings (1.1 µm
  wide, dividing at ~6.65 µm, max_length_std 0.3, width_std 0.05; same as
  dual-trench species A), the same crypt has ~4% collapsed cells (max 7%),
  with about 30 cells instead of about 90.
- **Opening width barely matters.** 1.5 µm and 3 µm openings both give ~4%
  collapse, so pressure at the exit was not the main cause.
- **Family machine reshaped** (user, 2026-12-08): a golden-ratio rectangle,
  deeper than wide, 12 x 19.4 µm, 1 µm top corners. E. coli rods form columns;
  0% collapse.
- **Decision (user): E. coli morphology for every device except the dual
  channel** (which keeps its two species).
- **Left open:** the ~4% of crypt cells that still collapse. Likely the
  segment chain folding under load (joints in `physics/joints.py` hold the
  chain only through the solver's iterations). Options if it matters: more
  solver iterations (`phys_iters`), or stopping growth of heavily compressed
  cells. Both are `Simulation` settings, so propose before changing.
- Runs, movies and summaries: `outputs/custom_geometry/` (see its README).

## Rendering polygon devices (2026-12-08)

- SyMBac's `Renderer` works unchanged for polygon devices: it draws the device
  from `interior_mask` / `scene_window`, which `PolygonGeometrySpec` provides.
  Phase contrast, fluorescence (simple fluo) and labels rendered for the family
  machine and both crypts. Same optics and stand-in "real" image as the dual
  trench (SyMBac's sample E. coli 100x, tiled to the device size).
- Script (local, not committed): `outputs/custom_geometry/scripts/render_device.py`.
- **SyMBac bug found:** `Simulation(load_sim_dir=...)` cannot reload a saved run.
  Unpickling `space_timeseries.p` fails with `TypeError: CellJoint.__init__()
  takes 4 positional arguments but 5 were given`: pymunk's unpickling calls the
  constructor with pymunk's own arguments, and `CellJoint` (`physics/joints.py`)
  overrides `__init__` with a different signature. Workaround in the script:
  load `cell_timeseries.p` directly and build the device into a fresh
  `pymunk.Space`.
- **Fixed 2026-12-08** on its own branch `fix/load-sim-dir-pickle` (from
  `main`). `CellRotaryLimitJoint` and `CellDampedRotarySpring` had the same
  problem. A small helper class, `_UnpickleWithPymunkInit`, reloads each joint
  through pymunk's own constructor, then restores the saved attributes;
  simulations are unchanged. New `tests/test_load_sim_dir.py` (each joint, and
  a real save then `load_sim_dir` round trip) fails without the fix; full suite
  passes (94 on `main`). The saved crypt run reloads and keeps stepping.
  - Pull request on the lab fork: bakshi-lab/SyMBac #1 (open).
    `bakshi-lab/SyMBac` is a fork of `georgeoshardo/SyMBac`, which has the same
    bug (identical `joints.py`).
  - **To decide after the 2026-12-09 meeting:** open the pull request to
    Georgeos's repo (`gh pr create --repo georgeoshardo/SyMBac --head
    bakshi-lab:fix/load-sim-dir-pickle`), and whether to keep or close #1.
  - Once merged into this branch, drop the workaround in `render_device.py`.

## Plan

1. `PolygonGeometrySpec` from a list of points: walls, inside/outside tests,
   tests. **Done 2026-12-07.**
2. Helpers `family_machine` and `crypt`, plus `from_points` to load a drawn
   outline (scale, napari's (row, col) order).
3. Simulation runs with cells staying inside. **Done 2026-12-07.**
4. Rendering, an example script, and the notebooks.

## How it works (step 1)

- `SyMBac/physics/polygon_geometry.py`. It plugs into the existing
  `GeometrySpec` interface (`microfluidic_geometry.py:86`), so `Simulation`,
  `Simulator` and the existing geometries are unchanged.
- **Input:** the inside face of the walls, as an open polyline in simulation
  pixels (y down). It starts at one end of the opening and ends at the other.
- **Walls:** one pymunk segment per edge, shifted outwards by the wall
  thickness so its inner face lies on the outline (same trick as the trench).
- **Inside tests:** even-odd point-in-polygon; distance to the nearest wall
  (the opening is not a wall).
- **Seed:** the highest inside point with at least 2 segment radii of room,
  nearest the middle. Can be set by hand with `seed_position`.

## Helpers (step 2)

- `family_machine(width, depth, corner_radius=0)` and
  `crypt(top_width, depth, opening_width, corner_radius=0)`: sizes in µm,
  converted with `pix_mic_conv` and `resize_amount` (same values as
  `Simulation`). Rounded corners are arcs of 8 points.
- `from_points(points, pix_mic_conv, resize_amount, points_pix_mic_conv=None,
  order="rc", opening_edge=None, simplify=0)`: a hand-drawn outline. Takes an
  array or a file (`load_outline`: `.npy`, plain 2-column CSV, or napari's
  Shapes CSV).
  - Draw a **path** in napari from one end of the opening round the walls to
    the other; or draw a **polygon** and say which edge is the opening with
    `opening_edge`.
  - `points_pix_mic_conv` is the µm/px of the image you drew on (defaults to
    the simulation's). Use 1.0 if the points are already in µm.
  - Saving from napari: `np.save("device.npy", viewer.layers["device"].data[0])`.

## Simulation check (step 3, 2026-12-07)

150 frames, cells 1.0 µm wide, 3 µm at division, no lysis, `resize_amount` 3.

| device | time | cells at end | cells that left | worst wall overlap |
|---|---|---|---|---|
| family machine 25 x 8 µm, 1 µm corners | 295 s | 84 | 2435 | 0.02 µm |
| crypt 16 x 12 µm, 1.5 µm opening | 883 s | 89 | 132 | 0.07 µm |

- Cells stay inside: the worst overlap with a wall is about one real pixel
  (0.065 µm) or less. Cells leave only through the opening.
- **Speed fix.** The first version spent 75% of the run in
  `cell_out_of_bounds`, which runs for every cell at every physics substep.
  Now the inside and distance tests are vectorised, and a coarse clearance map
  (`_sure_clearance`) skips the exact test for points well inside. That brings
  it down to about 20%.
- **Crypt jams.** The family machine fills and keeps flowing out through its
  whole bottom edge. The crypt fills up and jams: few cells get out through
  the 1.5 µm tip, and cells deep inside stop growing. SyMBac slows growth with
  compression (`simulation.py`, `cell_growth_rate_updater`: rate x
  compression^4), so they stay short and look round. It is also slower per
  frame (about 6 s vs 2 s), probably from the physics solver working on a
  packed colony rather than from the geometry.

## Assumptions

- **G1. One opening, a straight horizontal edge at the bottom.** This keeps the
  existing exit logic (`GeometrySpec.has_exited`). Side or multiple openings
  would need that generalised.
- **G2. Crypt shape (user, 2026-12-07):** a triangle pointing down, with the
  opening at the point: a wide closed chamber at the top that narrows to a
  small opening at the bottom. It mimics a physiological microenvironment with
  limited drug penetration. The tip is cut off, so the opening has a width;
  make it at least one cell wide so cells can leave. This matches SyMBac's
  orientation (closed end up, opening down), so no flipping is needed.
- **G2a. No drug field.** SyMBac has no drug or nutrient gradient, so the
  shape only affects packing and the images. If cells deep in the crypt should
  grow slower, growth would have to depend on distance from the opening. Not
  planned; only if asked.
- **G3. Projection pushes 1% past the radius**, so a cell pushed into a narrow
  corner settles in a few passes instead of creeping towards it forever.
- **G4. `characteristic_width`** (sets the Brownian jitter scale) is twice the
  largest wall clearance inside the shape. For a wide, shallow family device
  this is about twice the depth.
- **G5. The dual channel is not a polygon** (two channels plus a septum cells
  can cross). It stays `DualTrenchGeometrySpec` on `feat/dual-trench`, so its
  notebook needs that branch merged first.
- **G6. A drawn opening is levelled:** its two ends are set to their mean y.
  Draw the device upright, opening at the bottom; a tilted drawing is not
  rotated.
- **G7. Wall thickness stays in pixels** (default 10), also in the µm helpers.
  It only matters for the physics (thicker walls stop fast cells tunnelling);
  the rendered device comes from the outline, not the wall thickness.
