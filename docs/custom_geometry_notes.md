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
  - **Upstream (2026-12-10):** Georgeos already has an open pull request for the
    same bug, georgeoshardo/SyMBac #62 (`fix/persistence-live-cancel`, since
    July; it also passes our tests). So no separate upstream pull request; on
    hold while the user checks with Georgeos. #1 is ready to merge on the lab
    fork. If both merge, syncing the fork conflicts in `joints.py`: keep
    upstream's version.
  - Once merged into this branch, drop the workaround in `render_device.py`.

## Optics, septum, halo and canonical devices (2026-12-10)

From the 9 Dec meeting: compare synthetic and real images before any geometry pull
request (on hold until then).

- **Which lens we rendered with.** Every render so far used SyMBac's 100x example
  optics (NA 1.2, n 1.3, λ 0.75 µm, Ph3, 0.065 µm/px) matched to its sample image.
  Erez's data (NAS2 `rl627`, e.g. `20241030_exit_dyn_and_balanced_growth.nd2`) was
  taken with a **Nikon Plan Apo λ 40x Ph2 DM, NA 0.95, air**, 1.5x zoom,
  **0.108 µm/px** (ND2 metadata). Higher NA and finer pixels are why our cells look
  too crisp. SyMBac has no optics presets, so "Erez's optics" here means
  `PSF_generator(NA=0.95, n=1.0, condenser="Ph2", pix_mic_conv=0.108)` and a
  `Simulation` at `pix_mic_conv=0.108`. The ND2's phase-contrast wavelength is
  unclear (its metadata lists a 475/20 filter and 705 nm), so λ was fitted.
- **Gotcha:** `Renderer.render_synthetic` rebuilds the phase-contrast PSF with its
  own `sigma` argument (default 8.85), so the `apo_sigma` given to `PSF_generator`
  is ignored there. Fit and set `sigma`. Our earlier renders also used
  `defocus=3` by default.

### Septum contrast (feat/dual-trench)

- New `DualTrenchGeometrySpec(..., septum_opl_scale=1.0)` and `septum_mask()`. The
  renderer draws septum pixels at `fluid + septum_opl_scale * (PDMS - fluid)`:
  1 = the current look (full PDMS), 0 = invisible. Rendering only; physics
  unchanged. Tests in `tests/test_dual_trench_render.py`; full suite 180 passed.
- **Assumption S1:** the real septum shows less than the PDMS around it because it
  is thinner than the diffraction limit and lower than the chamber walls; a single
  OPL scale stands in for both. Not a height model.
- Sweep (1, 0.5, 0.25, 0.1) next to a real dual trench (Erez, position 0,
  frame 150): `outputs/dual_trench/images/2026-12-10_septum-opl-sweep.png`. In
  the real trench the septum is barely visible; **0.1-0.25 looks closest**
  (the user picks).
- Committed on feat/dual-trench (423e449, not pushed).

### Halo fit (todo from `project plans/2026-12-09_tracking-benchmark-and-halo.md`)

- Grid: condenser Ph1-Ph3, λ 0.475 / 0.65 µm, `sigma` 2-20, defocus 0-6, on an
  empty real trench, intensity along the trench axis over the 15 µm above the
  mouth (z-scored, up to 1 µm shift allowed). Table:
  `outputs/dual_trench/real_data/halo_fit.csv`; figure:
  `outputs/dual_trench/images/2026-12-10_halo-fit_profiles.png`.
- **It cannot match.** Every setting scores 0.79-0.85 (1 = no relation). The real
  profile has evenly spaced bright bands over the bottom ~12 µm, also across the
  PDMS between trenches, and a bright band ~2 µm above the dark main channel.
  The synthetic profile is flat. The cause is structural: SyMBac draws no main
  channel. The trench sits at the bottom edge of the image, so there is no
  edge for the PSF to ring from. `render_synthetic`'s `halo_*` arguments are a
  vertical intensity ramp, not this.
- **Done 2026-12-16 (branch `feat/main-channel`):** `render_synthetic(main_channel_um=...)`
  draws fluid below the mouth across the image, then a PDMS far wall as thick as
  the PSF kernel, convolves, and cuts both off again (phase contrast only;
  rendering only, no physics). Combined with the existing ramp
  (`halo_bottom_intensity=1, halo_top_intensity=0.5`, ramp over the last ~12 µm),
  the difference from Luisa's real brightness along the trench (last 30 µm, 3
  positions, z-scored) went 2.56 -> 1.08 (main channel only) -> 0.21. PSF radius
  50/150/300 made no difference. Script and figure:
  `outputs/optics_match/scripts/halo_main_channel.py`,
  `outputs/optics_match/images/2026-12-16_halo_main-channel.png`. Tests:
  `tests/test_renderer_main_channel.py`.
- **Next (16 Dec meeting):** treat the halo as part of the PSF (Airy disc) not
  an added ramp. Darker dual-chamber walls to match Erez's images; find what
  sets that darkness (side-loading trenches, PDMS thickness).

### Canonical devices (feat/custom-geometry)

- New helpers `bulb(diameter, opening_width)` and `inverted_crypt(top_width, depth,
  opening_width)`, and `canonical_device(name)` with defaults in µm
  (`CANONICAL_DEVICES`): family machine 12 x 19.4 (1 µm corners), crypt 16 top /
  12 deep / 1.5 opening (1 µm corners), inverted crypt 1.5 top / 12 deep / 16
  opening (0.5 µm corners), bulb 15 across / 3 opening. Tests in `tests/test_polygon_geometry.py`; full suite 125
  passed. Figure: `outputs/custom_geometry/images/2026-12-10_canonical-outlines.png`.
- **G8. Bulb opening** is the chord of the circle at the bottom, no neck: the
  wall is the rest of the circle.
- **G9. The crypt's corner rounding** trims its widest point to 14.5 µm (nominal 16).

### Collapse vs chamber size and shape (in progress)

- `outputs/custom_geometry/scripts/collapse_sweep.py`: same settings and collapse
  measure as 8 Dec (E. coli, one seed cell, 150 frames, phys_iters 15; collapsed =
  first and last segment < 0.3 µm apart; mean and max over the second half).
  Family machines keep the canonical depth (19.4 µm) and change width only.
  Results: `outputs/custom_geometry/simulations/2026-12-10_collapse-sweep/`.
- **G10.** "Areas 50-5,000 µm²" from the meeting: with a 19.4 µm depth the widths
  50-250 µm give 970-4,850 µm².
- So far: crypt 4.1% (max 7.1%; matches 8 Dec), inverted crypt 0%. Run time is
  the limit, not memory (~300 MB per run): a 50 µm chamber takes ~40 s per
  frame once full, 100 µm ~90 s and rising. Estimate for 250 µm: ~6-9 hours.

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

## To do: demonstration notebooks (2026-12-15)

Write demonstration notebooks for the new features (custom geometry and canonical devices, dual trench, septum contrast, reloading saved runs) to ship with the PRs. The QC notebooks used so far are working copies in `outputs/qc_notebooks/` and are not for the repo.

## Device outline from an STL file (built 2026-12-16)

Asked for (someone suggested an STL-to-geometry feature); the user said build it now, in the custom-geometry PR.

- `outline_from_stl(path, z=None, um_per_unit=1.0, opening_side="bottom", cut_at=None, chamber=None)` in
  `SyMBac/physics/polygon_geometry.py`: slices the mesh at height `z` (default: mid-height), joins the slice
  into polygons (shapely), turns the design so the opening is at the bottom, optionally cuts off the main
  channel `cut_at` µm in from the opening side, picks one chamber (left to right, default the largest), and
  opens its lowest flat edge. Returns the open outline in µm, y down.
- `from_stl(path, *, pix_mic_conv, resize_amount, ..., simplify=0.0, **kwargs)`: the same, passed through
  `from_points`, so it returns a `PolygonGeometrySpec`.
- trimesh and shapely are optional: `pip install SyMBac[stl]` (new extra in `pyproject.toml`). Imported inside
  the function with a clear error if missing. Installed in the laptop's `symbac` env.
- Tests: `tests/test_stl_geometry.py` (8; skipped without trimesh/shapely). Test solids are extruded by hand
  (shapely constrained Delaunay for the caps), so no triangulation engine is needed. Full suite: 133 passed.
- Demo: `outputs/custom_geometry/scripts/stl_demo.py` makes a made-up chip (main channel plus family
  machine, crypt and bulb) as an STL in mm, reads the crypt back, simulates 60 frames.
  Figure: `outputs/custom_geometry/images/2026-12-16_stl-demo.png`.

Assumptions (check with a real design):

- **S1.** The STL is the chamber's inside (the fluid volume, or the mould's raised SU-8 features), not
  the PDMS block. A PDMS block would give the chamber as a hole; not handled.
- **S2.** One slice height describes the chamber (single-layer design). Multi-height designs (e.g. a deep
  main channel and shallow trenches) slice differently at different `z`; pick `z` inside the trench layer.
- **S3.** Slice ends are rounded to 0.1 nm so neighbouring facets join; a real CAD export that isn't
  watertight may still fail ("no closed outline").
- **S4.** Curves come as many short facets; use `simplify` (µm) to thin them.
- **Still to do:** ask Erez for STLs of the canonical designs and the dual trench (decided 16 Dec: keep
  the canonical sizes as they are until then). Also check whether designs exist as 2D mask files
  (DXF/GDS), which would skip the slicing.

## Crushed ("stubby") cells in full trenches (2026-12-16)

- **Seen:** in single and dual trenches, 42-51% of cells in the last frame were
  1.1-1.5 µm long, barely longer than wide, while holding 30-40+ segments.
  Their segments were piled together: packed end to end, the chain telescopes.
- **Cause:** `Simulation` sets `PIVOT_JOINT_STIFFNESS = 5000 * radius_scale`
  (the config default is `np.inf`), so the joints that keep segments apart give
  way under pressure. Not the pixel size (lengths match at 0.065 and 0.108 µm/px
  over whole runs) and not bending stiffness (`STIFFNESS` x10/x100: identical).
- **Fix for trenches:** `cell_config_overrides={"PIVOT_JOINT_STIFFNESS": 5000 *
  radius_scale * 100}` -> crushed cells 0%; dual-trench median length 4.4 µm.
  Check: `outputs/2026-12-16_gallery/scripts/pivot_check.py`.
- **Not for chambers:** in the crypt the same setting folds cells into hairpins
  (ends < 0.3 µm apart: 37-49%, vs 3-4% with the default). Chambers never had
  crushed cells, so they keep the default. Folding in narrowing chambers stays
  open; next, per the 16 Dec meeting: the gravity parameter.
- **Also:** the 40x optics fit uses `apo_sigma`, PSF radius and `defocus` in
  pixels. When simulating at 0.065 µm/px and resampling to 0.108, scale all
  three by 0.108/0.065 (`outputs/2026-12-16_gallery/scripts/render.py`).
- The optics comparisons (Erez dual trench, Luisa fit, halo) were run on crushed
  simulations and need re-running.

## PDMS darkness beside the trenches (2026-12-17)

- **Measure:** mean brightness across one whole trench spacing, rows 14-24 µm
  above the mouth (above the mouth halo), averaged over every trench with cells
  in a frame, z-scored; difference = mean squared difference from the real
  profile. Luisa: 3 positions at T10 (before phage), 41 trenches, centred on the
  cell chain. Erez: T150 P0, 20 trenches. Scripts in
  `outputs/optics_match/scripts/`: `side_darkness.py` (real profiles),
  `side_sweep.py`, `shoulder_sweep.py`, `erez_side.py`, `side_figure.py`;
  figure `outputs/optics_match/images/2026-12-17_side-darkness.png`.
- **PDMS level:** `media_multiplier` is the PDMS, `device_multiplier` the
  fluid. A HIGHER `media_multiplier` draws the PDMS DARKER (bigger phase step).
  75 was far too low for both datasets; 250 fits both (40, tried 16 Dec, went
  the wrong way).
- **Luisa's trenches look ~7 µm wide:** the 1 µm cell chain runs down a bright,
  square-cornered channel ~6.5 µm across, edged by a dark band. No PDMS level or
  PSF reach (radius 50-200, apo sigma 2-8.85) reproduces it from a 1.1 µm
  outline. New `render_synthetic(outer_channel_um=3.0)` draws fluid 3 µm each
  side of the trench outline (rendering only; cells still meet the 1.1 µm
  physics walls). Likely a two-layer device (narrow deep slot in a wider,
  shallower channel): to confirm with Luisa's design.
- **Device edges are softer than the cells:** new
  `render_synthetic(device_blur_um=...)` blurs fluid + PDMS but not the cells
  (device edges at another depth from the cells). Best 0.3 µm (Luisa),
  0.6 µm (Erez).
- **Result (difference across the spacing):** Luisa 2.72 -> 1.14 with
  `media_multiplier=250, outer_channel_um=3.0, device_blur_um=0.3` (cell
  profile unchanged, 0.07). Erez 2.01 -> 0.71 with `media_multiplier=250,
  device_multiplier=60, device_blur_um=0.6`; his cell profile also improves,
  1.16 -> 0.85. Tests: `tests/test_renderer_main_channel.py`.
- **Still off:** real side troughs are broader and sit ~0.5 µm further out
  than synthetic; real Luisa cells look brighter than synthetic ones in these
  rows. Not yet re-run: the gallery, which still uses media 75.
- **Thickness, physics (unconfirmed):** the phase step is
  (n_PDMS - n_medium) x feature depth, about (1.41 - 1.33) x depth; the bulk
  PDMS slab lies over both trench and wall, so to first order its thickness
  cancels. Deeper features -> bigger step -> darker PDMS, until ~a quarter wave
  (OPL ~0.15 µm, depth ~1.9 µm at 0.6 µm light). So "deeper = darker" is
  expected, not "thicker slab = darker".

## SyMBac's AutoOptimiser on the side trenches (2026-12-17)

- Script `outputs/optics_match/scripts/auto_opt.py` (subclass of
  `SyMBac.auto_optimise.AutoOptimiser`: wider multiplier ranges, plus
  `main_channel_um`, `outer_channel_um`, `device_blur_um`; lens fixed). 240 TPE +
  60 CMA-ES trials, ~25 min per run. Gallery and scores:
  `outputs/2026-12-17_side-trench-gallery/` (`gallery.py`, `*_scores.csv`).
- Round 1, statistics only (EMD, PSD, GLCM, contrast, moments): wins its own
  loss but ignores where things are; on Luisa it blurs the cells away.
  Round 2, + side profile: erases Luisa's cells (fluid ~2). Round 3, + cell
  profile: cells back, side match slips.
- Scores (side / cells / loss): Luisa hand fit 1.13 / 0.07 / 4.07, round 3
  1.61 / 0.08 / 0.48. Erez hand fit 0.70 / 0.85 / 0.66, round 3
  0.61 / 0.92 / 0.29 (septum washes out). Use the hand fit for Luisa and
  round 3 for Erez (settings in `real_data/auto_opt_<dataset>_cells.json`).
  The loss moves ~±0.1 between identical renders (noise).
- Lesson: the optimiser needs spatial scores (device and cells); worth
  offering upstream. The manual 'sliding dials' optimiser is not yet tested.

## Gravity vs folding in the crypt (2026-12-17)

- `outputs/custom_geometry/scripts/gravity_check.py`, crypt, default joints,
  150 frames. Folded / crushed (2nd half): g=0: 4.1/4.2% (seed 0), 6.6/8.4%
  (seed 1); g=+10: 9.2/11.9% (seed 1); g=+20: 9.3/10.3%, 5.8/9.7%;
  g=-20: 14.8/19.1%; g=-50: 22/28%; g=+50: all cells pulled out. Gravity does
  not help; negative values clearly hurt. Folding stays open.

## Re-run with the crushed-cell fix (2026-12-17)

- `STIFF=1` in `luisa_fit.py` / `erez_wide.py`: joints x100 stiffer, own caches (`*_stiff.p`). Crushed cells
  (<1.5 µm): Luisa 52% -> 0%, Erez 49% -> 0%. Median length 1.5 -> 1.9 µm (Luisa), 2.3 -> 4.1 µm (Erez).
- Fits unchanged (`stiff_compare.py`, `real_data/stiff_compare.csv`): Luisa cell profile best 0.067 -> 0.061, same
  settings, 1152-setting ranking agrees (Spearman 0.99); Erez trench 1.16 -> 1.13 (1.2 µm channel), 1.55 -> 1.46
  (1.7 µm); halo 1.09 -> 1.08. The 16-17 Dec optics stand.

## Sliding-dials parameter scan (2026-12-17)

- `outputs/optics_match/scripts/dial_scan.py`: 512 Sobol points per dataset over `optimise_synth_image`'s slider
  ranges (multipliers -300..300 / -30..30, sigma 1-20x min, noise 0-0.01, defocus 0-20, halo 0-1, edge floor),
  device options at the hand fit, stiff sims. Scores: side, cells, loss. Figures `images/2026-12-17_dial_scan_*.png`,
  summary `real_data/dial_scan_summary.csv`.
- Half the points fail (halo_start > halo_end: the sliders allow it).
- Luisa: nothing beats the hand fit on both side and cells (best side+cells 1.21 vs 1.20).
- Erez: 6 points "beat" it (1.12 vs 1.55), but all are fakes: inverted cells (negative cell level, heavy defocus
  10-12) or no cells at all (`images/2026-12-17_dial_scan_erez_best.png`). The cell measure (profile across the
  trench, averaged along it) can't tell dark cells from bright ones or from none. TODO: add an along-trench term
  (cell/gap rhythm, sign of the cell contrast) before trusting any search.
- What matters: PDMS level (best 150-270: dark PDMS), fluid level (<= ~50), apodisation sigma (6-17); noise,
  halo and edge floor barely matter. Negative multipliers in the slider ranges are unphysical; the ranges could be
  clamped at 0.

## Halo as an Airy disc (2026-12-17)

- No: see `outputs/halo_airy/README.md`. Lens rings give ~0.7 µm bands reaching ~3 µm; true defocus gives
  shrinking spacings. Erez's bands are 2.3-3.9 µm apart, growing with distance, up to ~12 µm. Hypothesis:
  interference in a thin gap near the main channel (device, not optics); questions for Erez in that README.

## Luisa model v2: three fixes + phiX174 preset (2026-12-17, evening)

- Gallery 10 real (sharpest trenches, xy003-005, 1.5-3.5 h) vs 10 synthetic:
  `outputs/2026-12-17_luisa-fit-gallery/` (README has the table). v1 drew the channel beside the slot 3.4-4.2x the
  PDMS (real 1.03x): the side-profile score was z-scored, so blind to level.
- Fix 1: renderer `outer_channel_level` (0 = PDMS, 1 = fluid, default 1 = old behaviour) and a fit to real brightness
  ratios (`optics_match/scripts/level_fit.py`): PDMS 150, fluid 100, level 0.1, cells 2.5, halo top 0.8.
  Lesson: fit levels to ratios (image / its own PDMS level), never to z-scored profiles alone.
- Fix 2: trench 1.3 µm with cells up to 2.4 µm matches the share of tilted cells (23% vs 24%; 21 real cells).
  1.1 µm: 0-4%. Wobble of the darkest column could not separate widths (noise).
- Fix 3: `SyMBac.drawing.reshape_cell` (roundness 0 capsule .. 1 ellipse, width/length scale; keeps septum
  narrowing and bends) and `Simulation.draw_simulation_OPL(cell_shape=...)`: a function of the cell snapshot
  returning reshape arguments, or None. Drawing only; masks follow. Tests: `tests/test_reshape_cell.py`.
- Preset `SyMBac/presets/phix174_ecoli_c.py`: geometry, stiff joints, PSF, render levels, healthy roundness 0.6,
  infection rounding schedule (placeholder numbers: rounding over 30 frames to roundness 1, width x1.35,
  length x0.75; infections at frames 60-120; fixed per cell ID). Tests: `tests/test_preset_phix174.py`.
- Open: synthetic cells narrower than real (dark body 0.78 vs 1.04 µm): try cell width ~1.2 µm; roundness maybe
  ~0.3; measure real infected-cell shapes (5-7 h) to replace the placeholders.
- v3 (late 17 Dec): preset now trench 1.5 µm, cells 1.2 µm wide, roundness 0.3 (dark body 1.86 x 1.00 vs real
  1.83 x 1.04 µm; `optics_match/scripts/cell_width_check.py`). Infection look in real data (5-7 h): swollen round
  dark cells AND pale lysed ghosts that stay in the trench (`3body/outputs/2026-12-17_infection_shapes/filmstrips.png`);
  threshold measures can't size the round cells: hand-outline ~20-30. Ghosts are not modelled yet.
