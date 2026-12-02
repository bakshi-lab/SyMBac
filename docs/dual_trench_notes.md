# Dual-trench design notes

Working notes for the dual-trench (two-channel) mother machine feature.
Tracks the problem as understood, decisions made, and assumptions that are
**deliberately simplified for the first version** and may need revisiting.

## The setup being modelled

- Two parallel mother-machine trenches separated by a PDMS septum.
- **Each channel is fed a different species.** Each channel is seeded with its
  own population.
- The septum is meant to keep the populations apart, but the PDMS barrier does
  not always reach the required height. Cells can occasionally slip over it,
  **at any point along its length**.

## Revised plan (supersedes the original steps 3–5)

1. **Sealed dual trench, geometry only.** Two channels, curved closed ends,
   outer walls, full-length septum. Inside = in either channel, not in the
   septum. Unit test of the geometry alone. *(Unchanged.)*
2. **Visual check.** Example script that runs a short simulation and saves one
   rendered frame plus the device mask as PNGs. Renders **without the
   microscope stage**: the stage-1 cell image (`draw_simulation_OPL`) with
   the geometry's `interior_mask` overlaid. No PSF or real image needed.
3. **Two species.** 3a (done): `CellConfig.SPECIES`, daughters inherit
   the mother's config, `CellSnapshot.species`. 3b (done): `Simulation(extra_hooks=...)`;
   `seed_right_channel(geometry, species, config_overrides)` in
   `SyMBac/physics/dual_trench_species.py` seeds species B; species A is set
   with `cell_config_overrides={"SPECIES": "A"}`. Species B's
   `config_overrides` are in simulation-pixel units (micron-level species
   settings are still an open question).
    Seed one cell of each species in its home channel
   (A = left, B = right). Every cell carries its **species identity**,
   inherited by daughters. Home channel follows from species.
4. **Sealed test (done).** `tests/test_dual_trench_sealed.py`; see "Sealed septum findings".
    With `septum_permeability = 0`, a test runs N steps and
   asserts no cell's centre ever enters the other species' channel.
5. **Leaky septum.** The septum stays full-length and solid in the physics.
   Add `septum_permeability`, the per-frame chance that a cell lying against
   the septum hops to the mirror position on the other side (x → −x).
   v1: same chance all along the septum (A2); a hop only if the target space
   is free (A1). Add a helper that counts, per frame, cells of each species
   in the wrong channel. Test: p = 0 gives no crossings; a high p gives some.

**Future steps (agreed, not scheduled):**
- Species-specific physical parameters (flexibility, size, growth) for A and B.
- Permeability that varies along the septum, p(y) (A2).
- Hops that push into an occupied space instead of failing (A1).
- Optional engine cleanup: let `Simulator` accept a list of initial cells,
  each with its own config, as the authors' TODO at
  `physics/simulator.py:72` suggests. Would replace the "seed B in a
  setup-finished rule" workaround and suits two species with different
  configs. Engine change, so needs approval.

**Why seed B is added after the walls (v1):** `Simulator` creates its single
seed cell inside its own `__init__` (`simulator.py:118`), before any
setup-finished rules run. Walls are built by such a rule (`create_geometry`),
so the order is cell A → walls → cell B. Physically irrelevant: no time
passes during setup, and the first physics step happens in the frame loop.

## Decisions so far

| # | Decision | Status |
|---|----------|--------|
| D1 | The septum runs the full trench length and is always solid in the 2D physics engine. Crossing is modelled as a random "hop" event, not as holes in the wall. | Proposed |
| D2 | Hop = move a cell lying against the septum to the mirror position on the other side (x → −x, septum at x = 0). | Proposed |
| D3 | One adjustable factor, `septum_permeability` = probability a cell against the septum hops, per frame. 0 = sealed. | Proposed |
| D4 | The earlier idea of a shorter septum with a gap at the open end is dropped (superseded by D1–D3). | Proposed |
| D5 | Every cell carries a **species identity** set at seeding and inherited by daughters. "Home channel" follows from species. "Wrong channel" = current channel ≠ home channel. | Proposed |
| D7 | **Species is stored on the cell's config** (`CellConfig.SPECIES`), so label and physics cannot disagree. Daughters inherit the mother's config (`DivisionManager`), and `CellSnapshot.species` records it for saved frames, lineage tables and export. Chosen over a side table `{ID: species}` and a separate `SimCell` slot. | **Confirmed by user** |
| D6 | **The two species have different physical properties** (e.g. *E. coli* vs *B. subtilis*: flexibility, size, growth). Each species has its own `CellConfig`, and every cell, including daughters, must keep its own species' config. | **Confirmed by user** |

## Assumptions to revisit (simplified for v1)

### A1. A hop happens only if the target space is free
- **v1:** if the mirror position overlaps another cell, the hop fails.
- **Unknown:** whether this matches reality. A cell slipping over the barrier
  might instead push its way in and displace neighbours.
- **Alternatives:** hop anyway and let the physics push cells apart; or hop to
  the nearest free spot.

### A2. Permeability is the same along the whole septum
- **v1:** one value of p for every height y along the trench.
- **Unknown:** real PDMS defects are probably local (low spots), so p likely
  varies with position.
- **Alternatives:** a profile p(y): fixed weak spots, or random weak spots drawn
  once per simulation (one physical chip).

### A3. Units of the permeability factor
- **v1:** probability per cell per simulation frame.
- **Open:** whether to express it as a physical rate (e.g. crossings per cell
  per hour) and convert using the frame duration.

### A4. Only cells touching the septum can hop
- **v1:** a cell is a hop candidate only if it lies against the septum.
- **Open:** the exact "against" distance threshold (e.g. within one cell radius
  of the septum face).

### A5. Species rendering
- Resolved in part: the species **must** differ physically (see D6).
- **Open:** whether they should also look different when rendered (e.g.
  different fluorescence, different optical density).

### A6. Physics settings shared by both species
- **v1:** global physics settings (`PhysicsConfig`: solver `ITERATIONS`,
  `DAMPING`, `DT`) are shared by both species. Only `CellConfig` differs.
- **Note:** `config.py:156` warns that long, floppy cells may need more solver
  iterations. Set `ITERATIONS` high enough for the floppier species.

## Species physics: what "flexibility" is in the code

A cell is a chain of circles ("balls") joined by joints ("string"). Built in
`physics/joints.py` from the cell's `CellConfig` (`physics/config.py:70–102`):

| `CellConfig` field | Role |
|---|---|
| `MAX_BEND_ANGLE` | Max bend allowed at each joint (rotary limit joint). Larger = floppier. `config.py:92` notes 0.01 normal, 0.05 good for E. coli in MM. |
| `STIFFNESS` | Max force the bend limit can apply (`joints.py:55`). Lower = easier to exceed the limit. |
| `ROTARY_LIMIT_JOINT` | Use the bend-limit joints at all. |
| `DAMPED_ROTARY_SPRING`, `ROTARY_SPRING_STIFFNESS`, `ROTARY_SPRING_DAMPING` | Optional springy bending instead of a hard limit. |
| `PIVOT_JOINT_STIFFNESS` | How firmly neighbouring balls stay connected (`joints.py:39`). |
| `GRANULARITY`, `SEGMENT_RADIUS` | Ball size and spacing: cell width and joint spacing (`joints.py:31`). |
| `GROWTH_RATE`, `BASE_MAX_LENGTH`, `MAX_LENGTH_STD`, `WIDTH_STD`, `SEPTUM_DURATION`, `MIN_LENGTH_AFTER_DIVISION` | Growth and division behaviour. |

### Code finding: division uses one global config, not the cell's own
`DivisionManager` (`physics/division_manager.py`) is created once with the
simulation's single config (`simulator.py`, `DivisionManager(self.space,
initial_cell_config)`) and uses `self.config` throughout:

- **Daughter creation**, line 149: `SimCell(..., config=self.config)`. The
  daughter's config is the global one, not her mother's.
- **Division timing and limits**: `SEPTUM_DURATION` (line 68),
  `NUM_SEPTUM_SEGMENTS` (76, 91, 118), `MIN_LENGTH_AFTER_DIVISION` (33, 137–142).
- **Joint bookkeeping** at the split: `ROTARY_LIMIT_JOINT` /
  `DAMPED_ROTARY_SPRING` flags (160–178).

Consequences for a species-B cell:
- At the moment of division, the daughter keeps the mother's existing joints,
  which are sliced from the mother (line 159). Her current shape is correct.
- **But her `config` is species A's**, so every segment and joint she adds as
  she grows, her growth rate, her division length, and everything she passes
  on uses species A's physics. Within a generation or two, species B would
  effectively become species A.
- Septum timing and minimum lengths come from the global config for **every**
  cell, whatever its species.
- If the two species used different joint types (e.g. one with springs, one
  with limits), the flag checks in lines 160–178 could slice or remove the
  wrong joint lists.

A post-division hook cannot fully fix this: it runs *after* `split_cell`, so it
could set `daughter.config`, but the septum timing and the joint handling
inside the split have already used the global config.

**Fix (done in step 3a):** in
`DivisionManager`, use the dividing cell's own config (`cell.config`) instead
of `self.config`, and create the daughter with `config=cell.config`. For
single-species simulations nothing changes, because every cell's config *is*
the global config. Needs a regression test that a daughter keeps her mother's
config.

## Code constraints found so far

- `Simulator` creates exactly one seed cell (`physics/simulator.py:117–121`).
  A second seed needs a post-init hook.
- `Simulation.run_simulation` builds the hook lists itself
  (`simulation.py:689–697`), so hooks cannot be added from outside without a
  small change to `Simulation`. Needs approval before step 3.
- `CellSnapshot` copies a fixed set of fields. Species identity must be added
  to it, or reconstructed afterwards from the lineage (`mother_mask_label`).
- Post-step hooks run every physics sub-step, not once per frame. A per-frame
  hop needs either a frame-boundary check inside a post-step hook or a small
  change to `Simulation`.
- A custom `geometry=` is used as-is, in **simulation pixels**, not microns
  (`simulation.py:356–358`; only the default trench is converted from
  microns). `trench_length` / `trench_width` are still required by
  `Simulation` but do not shape a custom geometry. The dual-trench spec must
  be given pixel sizes (`microns × resize_amount / pix_mic_conv`), so consider
  a helper that builds it from microns.
- The render canvas is sized from cell positions (`drawing.py:372`), so a
  channel with no cells may be cropped in rendered images.

- `Simulation` converts one set of micron-scale cell parameters (`cell_width`,
  `cell_max_length`, `width_std`, ...) into one pixel-scale `CellConfig`
  (`simulation.py:335–402`). A second species needs its own parameter set and
  its own conversion, and its seed needs its own `START_POS` in the right
  channel (`CellConfig` is frozen, so use `dataclasses.replace`).

## Sealed septum findings (step 4)

- Over 40–60 frame two-species runs (≈750 cell snapshots each) no cell
  centre, and no single segment, entered the other channel: default
  (`teleport`) jitter on or off, `velocity` and `impulse` jitter modes, and
  septa of 1.0 µm and 0.3 µm.
- The test fails as intended when the septum segment is removed (species B
  cells reach the left channel by frame 5).
- Walls are slightly soft: under growth pressure, segment centres get within
  ~0.45 radii of a wall face in the default mode (the ball overlaps the wall
  by about half a radius). The single trench's side walls show the same
  (~0.47 radii), so this is existing pymunk contact behaviour, not the
  septum. `velocity`/`impulse` modes project bodies back and hold 1.0 radii.
  A septum thinner than about one cell radius would leave little margin.

## Rendering notes

- Rendering has two stages: `Simulation.draw_simulation_OPL`
  (`simulation.py:883`) draws cells only (OPL image + mask), then `Renderer`
  (`renderer.py:136`) adds the device via `interior_mask` / `scene_window`
  (`renderer.py:925–928`) and applies PSF blur, downscaling, noise and
  matching to a real image.
- The full `Renderer` needs a **real image to match** (`renderer.py:159`).
  For realistic dual-trench output this should be a real image of an actual
  dual-trench device. Not needed for the step 2 visual check.
- The `symbac` conda env (clone of `3body` + pytest + pyqtgraph, SyMBac
  installed editable) lacks `jax` and `chromatix`, which pip reports as
  SyMBac dependencies for the optics. Install them before using `Renderer`.

## Display notes

- Plots use the user's soft PiYG palette (accessibility): background
  `#F7F7F6`, walls `#D1D1D6`, species A `#e897c4` (PiYG 0.25), species B
  `#9acd61` (PiYG 0.75).
- `dual_trench_live.py` recolours SyMBac's live viewer from the script
  (a colour table on a subclass), without editing `SyMBac/live_viewer.py`.
- The live viewer marks each cell with `species_value(config.SPECIES)`
  (`SyMBac/live_viewer.py`; unlabelled cells stay 255, walls 96), so
  `dual_trench_live.py` colours species A pink and B green with a lookup
  table. Approved change to existing SyMBac code; default grey look is
  visually unchanged.

## Open questions for the user

- [ ] Units of the permeability factor (A3).
- [ ] Whether to approve the small `Simulation` change needed for extra hooks.
- [x] `DivisionManager` change (use `cell.config`): done in step 3a.
- [ ] (For now: `config_overrides` in pixels.) How the user wants to specify species B: same micron-scale arguments as
      `Simulation` (width, max length, ...) plus flex settings, or a full
      `CellConfig`?
- [x] Cap wall thickness next to the septum: at most `barrier_thickness`, reduced so the
      cap never reaches the other channel (just under `septum_thickness / 2` for a thin
      septum). Caps are built as joined chords, not the single trench's tangent stubs,
      which poked ~0.8 px into the neighbouring channel next to a thin septum.
- [ ] Are real images of the dual-trench device available, for matching in
      the full `Renderer`?
- [x] Branch: `feat/dual-trench` created from `upstream/main`.
- [ ] Test environment: no local env runs the full suite (`relation` lacks
      `pymunk` and has a broken `napari`; `3body` lacks `pytest`). Set one up
      (e.g. install pixi and use `pixi.toml`).
