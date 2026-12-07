# Custom geometry: working notes

Branch `feat/custom-geometry` (from `main`). Goal: any device outline (family
machine, crypt, a shape drawn in napari), plus notebooks for the dual channel,
family device and crypt.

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
