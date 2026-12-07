# Dual-trench design notes

User guide: `docs/dual_trench_guide.md`. Playground: `docs/source/examples/dual_trench_live.py`. Movie: `docs/source/examples/dual_trench_movie.py`.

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
5. **Leaky septum (approved design, 2026-12-02; see A7, A8).**
   - Pressing on the septum is measured each physics step (collision
     callback on the septum).
   - Once per frame, a pressing cell starts crossing with chance
     `permeability` x (its press / a typical press in the same run).
   - While crossing, the septum ignores that cell (collision filter) and an
     explicit sideways drive moves it across; `crossing_frames` (default 3)
     sets the unobstructed duration, so crossings are recorded part-way.
     Collisions with walls and other cells stay on (replaces A1: crowding
     decides whether it squeezes in or stalls).
   - Finishes when fully in the other channel; gives up and slides back
     after `give_up_frames` (default 10; `None` = can stay stuck).
   - Daughters born mid-crossing inherit the crossing state.
   - All in one `SeptumCrossing` object, `SyMBac/physics/septum_crossing.py`.
   - Counter: per frame and species, `total`, `in_home_channel`,
     `crossing`, `in_other_channel`.
   - **5a-2 prototype findings (2026-12-02, not committed):** in a packed
     single-file channel there is no room for an extra cell unless the far
     column moves along the channel, so a sideways drive either bulldozes
     (velocity override: cell-cell overlap median 0.34 radii vs 0.02 without
     crossings; force limited to 30x a typical septum press: overlap p90 0.37)
     or stalls (limit 1x: 6 starts, 0 finished, cells hang part-way in 31% of
     cell-frames). "Daughters inherit the crossing" cascades while a cell
     hangs (6 starts -> 96 inherits). Progress-based give-up misses slow
     creep. Design revision pending user decision.
   - **"Try and see" re-measured (push_strength 3/10/30, permeability 0.02,
     60 frames):** a cell part-way across sits in both packed columns, which
     push on it lengthways, so it wedges and cannot finish or fall back;
     wedged cells divide and daughters over the septum continue (6 starts ->
     92 continuing daughters at 3x; 24% of cell-frames part-way). Only 30x
     usually breaks through (13 across, 8 fell back), with overlap p90 0.39
     radii vs 0.04 without crossings. Proposed next: "perch and drop" (climb
     onto the septum top, drop into adjacent space when it opens; local).
   - **Built (5a-2): energy-barrier "try and see" with option 3 (A10).**
     `SeptumCrossing(geometry, permeability, push_strength=10,
     crossing_frames=3, give_up_frames=10, seed)`; phases climb -> commit
     (centre past the septum's middle) -> drop, or climb -> give_up -> fall;
     divisions send each part downhill. Measured at push 10x, permeability
     0.02, 60 frames: 1.0 µm septum: 5% of cell-frames part-way, 4% in the
     other channel, overlap p90 0.27 radii; 0.3 µm septum: 8%, 6%, p90 0.21
     (no crossings: p90 0.04). Committed cells often balance straddling the
     barrier in a packed trench and divide there (A10, check with real data).
     Reference images: `reference_images/co_culture/` (untracked, locally
     excluded via `.git/info/exclude`).
   - **5a-1 (done):** `"post_frame"` event in `Simulation(extra_hooks=...)`.
     **5a-2:** crossing mechanics + counter. **5b (done 2026-12-04):** renderer shows cells
     over the septum (`cell_region_mask`).

**Future steps (agreed, not scheduled):**
- Species-specific physical parameters (flexibility, size, growth) for A and B.
- Permeability that varies along the septum, p(y) (A2).
- Other crossing mechanisms: pole-first growth, motility (A8, Q5).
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

### A7. Crossings must be visible part-way (user requirement)
- **Rejected:** an instant hop (cell fully in one channel one frame, fully
  in the other the next). Cells would never be imaged straddling or on top
  of the septum, which real crossings over a low PDMS spot presumably are.
- **Requirement:** a crossing takes time, and cells can be recorded part-way
  across, overlapping the septum in the 2D image.
- **Open:** how long a real crossing takes; whether cells pause or get stuck
  on the barrier; whether a crossing cell squeezes past cells in the target
  channel. Design under discussion (step 5).

### A8. What drives a septum crossing (mechanism)
Hypotheses (to check against real data, Q5):
1. **Pushed sideways (pressure):** growth pressure, crowding and buckling
   press cells into the septum; at a low spot a cell pressed hard enough
   slides over. Predicts more crossings where the trench is crowded.
2. **Grows over, pole-first:** a tilted cell's pole lands on the barrier
   and its own elongation carries it over; the cell is bent over the
   barrier part-way. Predicts crossings that start at a cell tip.
3. **Swims (motility):** motile cells swim over a low spot. Predicts
   crossings largely independent of crowding. SyMBac has no motility
   model, so this would need an invented driving force.

**v1 decision (2026-12-02): mechanism 1.** A crossing starts with chance
per frame = permeability x how hard the cell presses on the septum (contact
force measured by the physics engine); the septum then stops colliding with
that one cell (superseded: see prototype finding below; an explicit sideways
drive moves it). The design keeps "what starts a crossing" separate from "what moves
the cell" so mechanisms 2 and 3 can be added later.
**Caveat:** crossing rates then depend on simulated pressure, which SyMBac's
growth/contact settings were not tuned for; permeability must be calibrated
against real crossing rates.

**Prototype finding (2026-12-02): existing forces do not carry a cell over.**
Two-species run, 90 frames, 1 µm septum. Pressing is measurable and common:
~10–14 cells touch the septum each frame (contact impulses via
`body.each_arbiter` / `arbiter.total_impulse`). But when the septum was made
see-through (collision filter) for a pressing cell, it never crossed: the
mother cell at the closed end, freed for 60 frames, stayed in its channel
centre and its edge never came within ~7 px of the septum face. Sideways
forces in the 2D model are small and fluctuating, and the far channel is
full of cells pushing back; a real crossing is a 3D escape over a low
barrier that 2D forces cannot reproduce. **Consequence:** mechanism 1 can
decide *when and where* a crossing starts (pressure-weighted), but the
movement across needs an explicit, documented sideways drive (a stand-in
for the 3D climb), with its speed as a parameter (relates to Q1).

### A9. Modelling principle: only local physics (user, 2026-12-02)
- Cells must not "know" anything they cannot touch. Rejected: starting a
  crossing only when the far side has free space (a non-local, "psychic"
  check).
- A crossing cell would physically push a space for itself. In 2D that means
  shoving the far column along the channel against growth pressure, so how
  hard a climbing cell can push relative to the trench's pressure is a model
  parameter (`push_strength`), to calibrate against real data (Q3).

### A10. Crossing as an energy barrier (user, 2026-12-02)
- Climbing onto the barrier is the hard, rare part (started by pressure,
  by chance). Once a cell's centre is past the middle of the septum it is
  committed and drops into the far channel ("activation energy"). An
  attempt that does not get past the middle within `give_up_frames` slides
  back to its own side.
- A thin septum leaves no room to "perch" on top, so a cell halfway over
  straddles both channels and must drop one way or the other.
- **Packed far channel (chosen: option 3):** the drop pushes with limited
  strength (`push_strength`), so the cell squeezes in where the far side
  yields and balances straddling the top where it does not, until space
  opens. Rejected: always forcing its way in (option 1, overlap up to ~0.4
  radii); always waiting for space without pushing (option 2).
- After a division mid-attempt, each part goes downhill: past the middle ->
  drops to the far side; not past -> continues the attempt; clear on its own
  side -> stays.
- **CHECK AGAINST REAL DATA:** whether cells ever balance straddling the
  barrier (Q2), how far side crowding affects landing (Q3), and the
  midpoint "commit" itself (Q1, Q5).

### A11. Committed crossings time out too (user, 2026-12-02)
- A committed cell that has not got into the far channel within
  `give_up_frames` of committing falls back to its own side; parts after a
  division keep their mother's clock. Replaces A10's indefinite balancing.
  Did not remove stuck cells (see "Observed: septum too permeable").

### A12. "Over the top" crossings (trial, 2026-12-02)
- Prototype `OverTheTopCrossing`: cells over the barrier ignore the septum
  and cells below, perch on top, land where they fit beside them. Did not
  work in packed trenches (see "Observed: septum too permeable").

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

## Step 5b: rendering cells over the septum (done 2026-12-04)

- New `GeometrySpec.cell_region_mask` (`microfluidic_geometry.py`): where cells
  may appear in rendered images. It defaults to `interior_mask`, so other
  geometries are unchanged. `DualTrenchGeometrySpec` returns interior + septum.
- `Renderer` (`renderer.py`, `generate_PC_OPL` inner function) clips cell
  pixels and labels to `cell_region` instead of the interior (2 lines). The
  device is still drawn from `interior_mask`, so the septum stays PDMS under
  the cell.
- Before: in **phase contrast**, cells over the septum were cut in both the
  image and the labels. Fluorescence mode was never clipped.
- `jax` 0.12.1 and `chromatix` 0.6.0 installed in `symbac` env.
- First render: `~/Desktop/symbac_preview/dual_trench_render_septum.png`,
  using SyMBac's sample single-trench *E. coli* 100x image as the "real" image.
  Limitations until real dual-trench data arrive: the output is cropped to the
  sample image's width (part of the right channel is cut off), and the
  intensities are matched to a single trench.
- **Open (A16):** cells on the ramp are drawn like any other cell (same
  focus, same brightness). Real ones are higher up, so probably defocused or
  dimmer. Check against raw data.

## Training-image settings (2026-12-07)

- **Septum width per run.** `dual_trench_render.py` draws the septum width
  from `SEPTUM_RANGE = (0.9, 1.3)` µm once per run (seeded by `SEED`), and
  prints it and puts it on the gallery. Only the render script does this; the
  live viewer and movie keep a fixed 1.0 µm.
- **Fluorescence images.** SyMBac already had fluorescence rendering (PSF modes
  `simple fluo` and `3d fluo`, from the original 2022 code). The render script
  now makes a second `Renderer` with a `simple fluo` PSF (NA 1.45, oil n 1.518,
  0.65 µm) and renders the same frames, so each frame has a phase-contrast and
  a fluorescence image that share one label mask.
- **A17. Every cell is fluorescent, in one channel.** Real data use different
  reporters, loaded at random, so a real fluorescence channel shows only some
  cells. Per-population channels would need the scene drawn once per
  population. Not done; ask if needed.
- **A18. Fluorescence is not histogram matched.** There is no fluorescence
  sample image, so only camera noise is applied; brightness is not fitted.
- **Mask difference.** SyMBac's fluorescence path does not clip cells to the
  device (`renderer.py`, `generate_PC_OPL`), so its own mask keeps 130–300
  extra pixels per frame: cell ends past the open end and slivers pushed into
  the outer walls. The script uses the phase-contrast mask for both images.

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

## PI feedback (2026-12-02, after the example movie)

- Two routes: (1) remake the device with a taller barrier so there is no
  crossover (height is diffraction-limited, so raise it by widening the gap
  between the trenches; slow but worth doing eventually); (2) allow some
  crossover in the simulation, so existing data and devices can be used.
- Crossing dynamics need not be accurate: the goal is representative
  training images for **snapshot segmentation**. Detect crossover events
  with a centroid check across the barrier, and match their frequency in the
  training set to the data.
- **Septum too thick:** in the movie the two lineages sit too far apart
  compared with real images. Reduce septum width to match the data.
- Also simulate **without the barrier** (a wider chamber with two lineages
  side by side) and combine training data from both kinds of simulation in
  appropriate proportions. A thinner septum makes the two look alike.
- **Decided (2026-12-03):**
  - Real-world matching (septum thickness, rates from Erez's data) waits until later.
  - **Pinned:** the realistic crossing physics (`SeptumCrossing`). It stays in
    the code unchanged, with no further work for now.
  - **Next:** a simple centroid crossover model for the dual trench.
  - **Open chamber deferred:** two lineages side by side with no septum
    belongs to the future family-machine model, not the dual trench.

## Answers from Erez (meeting 2026-12-03)

- **Colours (red, yellow, cyan):** "These are all different constitutively
  expressed reporters :) and loaded randomly" (Erez). So:
  - There are (at least) three labelled populations, not two, and each
    channel is filled at random. Both channels of a trench can carry the
    same colour simply because of how they were loaded, not because of a
    takeover. Takeovers need care when counting.
  - Open: are these different strains or species, or **one strain with three
    reporters**? If it is one strain, the physics (size, flexibility, growth)
    is the same on both sides and only the fluorescence colour differs. That
    would relax the "different physical properties" requirement.
  - Code impact: `seed_right_channel` currently refuses to seed both channels
    with the same species. Random loading means same-colour trenches are
    real, so that check may need to become optional. Fluorescence rendering
    could give each population its own colour channel.
- **Imaging: phase contrast and fluorescence**, both. No brightfield needed
  (SyMBac has no brightfield mode anyway).
- **Septum width: 0.9 to 1.3 µm** (clarified 2026-12-04: this is the septum,
  not the channels). The simulation's 1.0 µm is already inside that range, so
  the PI's "lineages too far apart" is not explained by septum width alone.
  It could be channel width (still unknown; we use 1.45 µm), or cells riding
  the ramp edges in real images. Still to clarify: is the range chip to chip,
  along the channel, or uncertainty?
  - For training data: draw the septum width per simulation from 0.9-1.3 µm.
- **Cross-section: the two channels are shaped like two inverted quarter-pipes
  that overlap.** The septum is not a vertical wall. It is a curved ridge
  where the two ceilings meet, so cells can scoot up the ramp between the
  channels. This explains the crossovers physically.
  - In a top-down image (and in our 2D model) a cell on the ramp sits between
    the two columns. So a thin septum, plus cells that occasionally pass it,
    is a fair 2D stand-in (supports the centroid model, A13–A15).
  - The effective septum in projection may be much thinner than 1 µm, which
    fits the PI's "lineages too far apart" point. The exact value depends on
    how far the ridge reaches down.
- **Hops need space on the other side.** In the key example Erez showed,
  cells hopped over only *after* their neighbours in the other channel had
  been lysed by phage. So p(hop) depends on occupancy on the far side: a
  crossing cell should not be able to push established cells out of the way.
  - Current centroid model: a leaky cell still collides with (and can shove)
    cells in the far channel. **Proposed: make that stricter** so hops only
    happen into free space. Options (undecided):
    (a) occupancy gate: a cell turns leaky only while the far channel next to
    it is empty; (b) a leaky cell yields: cells in the far channel cannot be
    moved by it, so it only enters gaps. Gaps come from the open end or from
    lysis (`lysis_p`), which mimics the phage example.
  - **Chosen: (b)** (2026-12-03). **(a) is noted as a possible option going
    forward**, if (b) is not enough. Avoid over-engineering either.
  - **Tried (b) as "light leaky cells"** (`leaky_mass`, a fraction of normal
    segment mass). It did not work. Leak 0.2, 200 frames, seed 0:

    | leaky_mass | lysis_p | crossovers | wrong side | side-by-side pairs | straddling |
    |---|---|---|---|---|---|
    | 1 | 0 | 32 | 12.8% | 308 | 165 |
    | 0.05 | 0 | 40 | 15.0% | 474 | 249 |
    | 1 | 0.005 | 43 | 46.7% | 369 | 235 |
    | 0.05 | 0.005 | 43 | 13.9% | 413 | 219 |

    A light cell is slower to start moving but still passes its neighbours'
    steady push straight through. Lightness changes inertia, not whether a cell
    can push. So mass does not make a cell yield. (The 46.7% run: lysis
    emptied part of one channel and the other species took it over, much
    like the phage example.) `leaky_mass` was removed.
  - **Switched to (a), occupancy gate** (2026-12-04, user's call). A cell that
    rolled "able" is let through the septum, once per frame, only while no
    part of another cell is past the midline beside it (its length plus one
    cell width each end). A cell part-way across stays let through.
    Trial (200 frames, seed 0; lysis_p is SyMBac's per-cell lysis chance):

    | leak_fraction | lysis_p | crossovers | wrong side | side-by-side pairs | straddling |
    |---|---|---|---|---|---|
    | 0.05 / 0.2 / 1.0 | 0 | 0 | 0% | 0 | 0 |
    | 0.05 / 0.2 | 0.005 | 0 | 0% | 0 | 0 |
    | 1.0 | 0.005 | 5 | 34.8% | 58 | 44 |

    Very strict, as intended. Packed channels never leave room beside a cell,
    so hops happen only after lysis opens a gap. Then the few crossers
    repopulate the emptied channel (a takeover, as in the phage example).
    `leak_fraction` is no longer the main dial: **the rate is set mostly by
    how often gaps open** (lysis), times `leak_fraction`. Check against the
    raw data before tuning further.
  - This revisits A9 ("no psychic checks"). The ramp geometry gives a
    physical reason for it: a cell on the ramp is already partly over the
    other channel, so it effectively "feels" whether there is room.
- **Size dependence (noted, not planned):** p(hop) likely also depends on the
  cell's size during growth. This is probably over-engineering for training
  data; leave it out unless the raw data shows it matters.
- **Plan: reverse-engineer the hop rule from observation.** Raw data of these
  situations (phage lysis, then hops) may be available from 2026-12-04. Check
  occupancy, size, position along the channel and timing before adding rules.

## Where hops happen (2026-12-04, left as is)

- Measured (3 runs, 300 frames, lysis 0.01): lysis is uniform along the
  channel (quarters, closed to open end: 12, 17, 14, 12 cells). Crossovers
  happen mid-channel (0.3-0.56 of the length). Near the open end, gaps close
  within a frame or two, because the whole column above slides down.
  Near the closed end they last longer, so lysis looks like it happens "at
  the top".
- The one real example showed a hop near the open end. Phage come in from
  the open end, so real lysis is probably not uniform.
- **Decision: leave it.** The goal is single-cell snapshot segmentation, and
  the hop's position along the channel matters little for that (see below).
  Possible later: lysis that rises towards the open end (own `post_frame`
  hook, `lysis_p=0`), and/or a looser gate.
- **What matters more for segmentation training:** what cells look like
  locally: cells on or over the septum, cells side by side, neighbours of the
  other species, and how they render (step 5b, fixed 2026-12-04: the renderer
  used to cut off cells over the septum). Also the spread of channel width
  (0.9-1.3 µm) and septum thickness.

## Centroid crossover model (step 6a, 2026-12-03)

`SyMBac/physics/centroid_crossover.py`, `CentroidCrossover(geometry, leak_fraction, seed)`.
It is the simple model for training data. `SeptumCrossing` is pinned and unchanged.

- **A13 Leaky cells.** Each newborn cell (the seed cells, and both parts of
  every division) is leaky with chance `leak_fraction`: the septum does not
  collide with it. *Since 2026-12-04: "able to cross", let through only
  beside free space (occupancy gate, see "Answers from Erez").* Nothing pushes it; it crosses only when crowding shoves it
  sideways. Daughters roll again rather than inherit (Q-a, approved).
- **A14 Settling.** Once a leaky cell's centroid has passed the midline, or
  once it divides and rolls solid, it becomes solid to the septum again. This
  only happens when all of its segment centres are on one side of the midline,
  so the septum never pulls a cell's two ends apart. A leaky mother's daughter
  starts leaky, because division would otherwise make it solid in the middle
  of the septum.
- **A15 Counting.** A crossover is counted when a cell settles on the other
  side from where it last settled. A daughter starts with its mother's side.
  The first version counted every centroid flip: one cell wobbling across
  the midline logged up to 7 events, so that version was replaced.
- **Rate**: `crossover_rate` = crossovers / (cells summed over frames,
  warm-up included). `centroid_channel(snapshot, geometry)` tells which
  channel a recorded cell is in.

Trial (playground species, septum 1 µm, resize 1, 200 frames, seed 0):

| leak_fraction | crossovers | per cell per frame | cell-frames on wrong side (centroid) | straddling cell-frames |
|---|---|---|---|---|
| 0 | 0 | 0 | 0% | 0 |
| 0.02 | 3 | 0.0019 | 3.7% | 19 |
| 0.05 | 8 | 0.0050 | 4.7% | 45 |
| 0.1 | 17 | 0.0101 | 7.2% | 81 |
| 0.2 | 32 | 0.0177 | 12.8% | 165 |
| 0.5 | 54 | 0.0256 | 18.3% | 341 |
| 1.0 | 42 | 0.0180 | 20.1% | 468 |

- Up to about 0.2, the rate is roughly proportional to `leak_fraction`
  (about 0.09 x leak). Higher values saturate: the channels behave like one
  wide chamber, and many cells sit over the septum. Use `leak_fraction` ≤ 0.2.
- Up to 0.05, the stills look clean. At 0.2, cells pile up over the barrier.
- Wrong-side cell-frames are much higher than the crossover rate, because a
  cell that crosses stays in the other channel (and its daughters too)
  until it is flushed out. **Which of the two to match to the data
  (crossover events, or the fraction of cells in the wrong channel) is open:
  Q7.**
- One run per setting, a single seed: these are rough numbers.

## Observed: septum too permeable (playground run, 2026-12-02)

Playground defaults (permeability 0.02, push 10x, give_up 10, septum 1 µm,
species A 1.1 µm wide, B 1.0 µm), live viewer frames 165 and 189 of 302:

![frame 165](images/dual_trench/2026-12-02_too-permeable_frame165.png)
![frame 189](images/dual_trench/2026-12-02_too-permeable_frame189.png)

- Species B cells get stuck in species A's channel, side by side with the A
  column and partly inside the septum (a channel is one cell wide), then keep
  growing and dividing there: a B column "repopulates" A's channel. By frame
  189 a second B column also sits over the septum on the right.
- **Cause:** option 3 (A10) lets a committed cell balance on the barrier
  indefinitely when the far side does not yield. It is see-through to the
  septum while crossing, so in practice it lives inside the septum, and its
  daughters inherit the crossing, so the stuck population grows.
- Lowering `permeability` makes this rarer but does not remove it.
- **Tried (A11, approved): committed cells also time out** after
  `give_up_frames` and fall back; daughters share the mother's clock.
  Playground settings, 200 frames: did not fix it. By the time a cell gives
  up, its own channel has closed behind it, so falling back stalls too and
  has no time limit; falling cells divide and pass it on.
  | Code | permeability | part-way per frame (mean/max) | longest part-way | wrong channel |
  |---|---|---|---|---|
  | before | 0.02 | 1.96 / 6 | 32 frames | 0.4% |
  | A11 | 0.02 | 3.46 / 7 | 44 frames | 0.0% |
  | A11 | 0.002 | 0.69 / 5 | 31 frames | 0.0% |
- **Tried and rejected: "settle"** (after falling back also times out, the
  septum becomes solid to the cell again and pushes it out). Bounded the time
  part-way (longest ~22 frames) but is violent: the collision correction tore
  neighbouring cells apart into separate balls for a frame or two.
- **Root problem:** a straddling cell sits in two packed single-file columns.
  A sideways push cannot slide a column along the channel to make room
  (only when level with a gap between two cell ends), so it can move neither
  way. In 3D the cell would go over the top; 2D has no room for that.
  Design paused pending real crossing data (Q1-Q6).
- **Tried (A12): "over the top"** (`OverTheTopCrossing`, prototype): a
  climbing cell ignores the septum and cells below, perches on the septum,
  and lands only where a cell of its shape fits beside it (else home after
  `give_up_frames`, else stays). Playground settings, 200 frames:
  | permeability | part-way per frame | longest part-way | wrong channel | inherits | overlap, normal cells (max) |
  |---|---|---|---|---|---|
  | 0.002 | 3.07 / 7 | 147 frames | 0.0% | 115 | 1.46 radii |
  | 0.02 | 7.14 / 14 | 47 frames | 7.3% | 372 | 2.08 radii |
  Worse: in a packed trench the space beside a perched cell rarely opens, so
  perched cells grow and divide on the barrier, and lie on top of cells
  below. Same root problem: no room for an extra cell in a packed column.
  Prototype removed from the code (2026-12-02); this write-up is the record.
- **Status (2026-12-02):** crossings paused until real data. Playground and
  movie script default to a sealed septum (`PERMEABILITY = 0`). Two extra
  questions added to the meeting file: are channels full when crossings
  happen; does a crossed cell end up in line with the column or alongside.
- Full screenshots (with terminal) kept locally, untracked:
  `reference_images/screenshots/`.
- **Unrelated existing bug seen in the same run:** pressing a key in the live
  viewer raises `AttributeError: type object 'Qt' has no attribute
  'Key_Escape'` (`SyMBac/live_viewer.py:170`); with PyQt6 the name is
  `Qt.Key.Key_Escape`. Only breaks the Esc-to-close shortcut.

## Reference images (2026-12-02)

`reference_images/co_culture/2_strain_co_culture_{1,2,3}.png` (untracked,
excluded locally). Observations:
- Very small (271x202, 357x202, 440x197 px), 8-bit RGBA PNG, no metadata,
  soft edges: likely crops/screenshots of a figure or viewer, not raw data.
  Not usable for calibration or `Renderer` matching.
- False-colour composites: mother-machine trenches (closed end up, feeding
  channel at the bottom); one yellow cell protrudes from an open end.
- Many trench outlines contain two columns of cells, often different
  colours side by side (e.g. red | cyan): consistent with dual trenches.
  Some have one colour in both columns (seeded that way, or taken over
  after crossing? unknown).
- Three colours (red, yellow, cyan) for a "2 strain" co-culture: meaning
  unknown.
- Septum not resolvable; single frames cannot answer Q1-Q3.

## Questions for Erez (meeting 2026-12-03)

Meeting copy: Google Drive, `3body/meetings/2026-12-03_dual-trench-questions-erez.md`.

1. **Answered (user, 2026-12-02): yes**, each trench outline is a dual
   trench (two channels separated by a septum).
2. Are these example/illustration images or real data? Can we get raw data:
   original format (e.g. 16-bit TIFF/ND2), pixel size (µm/px), objective,
   channels (phase contrast + which fluorescence), frame interval, length
   of time-lapse?
3. What do red, yellow and cyan mean for a two-strain co-culture? Which
   strains and fluorescent proteins? (User has asked; awaiting answer.)
4. Device dimensions: channel width, length and depth; septum thickness
   (Q6) and height; is the septum full-length; where is it low?
5. Crossings: how often; how long does one take (Q1); do cells sit on the
   barrier (Q2); what happens when the far channel is crowded (Q3); where
   along the trench; are the strains motile (Q5)?
6. Trenches with one colour in both channels: seeded that way, or taken
   over after crossing?
7. Per-strain cell length at division, width, growth rate and flexibility
   (for the two species' settings).
8. Are there segmentations or tracking results we could compare against?

## Open questions for the user

**To answer from real dual-trench data (no access yet; pinned 2026-12-02):**
- [ ] Q1. How long does a septum crossing take: under one frame, a few
      frames, minutes?
- [ ] Q2. Do cells sit on the barrier for a while, or get stuck there?
- [ ] Q3. When the far channel is crowded, does a crossing cell squeeze in
      and push others along, or wait / go back?
- [ ] Q4. Does a cell on top of the PDMS look different (focus,
      brightness) from one in a channel? Affects rendering.
- [ ] Q6. How thick is the real septum? Tests use 1.0 µm and 0.3 µm. A
      thinner septum makes a straddling cell overlap both columns more.
- [ ] Q5. What drives a crossing: being pushed sideways (crowding, growth
      pressure, buckling), growing over the barrier pole-first, or motility?
      Are the strains motile in the device? (See A8; v1 uses mechanism 1.)

**Other open questions:**

- [ ] Units of the permeability factor (A3).
- [ ] Whether to approve the small `Simulation` change needed for extra hooks.
- [x] `DivisionManager` change (use `cell.config`): done in step 3a.
- [x] (Done 2026-12-02: `SyMBac.physics.species.Species`, in microns, converted like `Simulation`'s own settings.) How the user wants to specify species B: same micron-scale arguments as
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
- [ ] **Q7** Match the training data on crossover events per cell per frame, or on
      the fraction of cells in the wrong channel (centroid)? The latter is what
      a single snapshot shows.
