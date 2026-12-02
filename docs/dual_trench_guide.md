# Dual-trench simulations: user guide

Two mother-machine channels side by side, separated by a PDMS septum, each
seeded with its own species. Cells can slip over the septum at a tunable rate
and are recorded part-way across. Design decisions and open questions are in
`docs/dual_trench_notes.md` (referred to below as A1, Q1, ...).

## Quick start

```bash
conda activate symbac
python docs/source/examples/dual_trench_live.py        # 300 frames; add a number to change
```

All settings are at the top of that file: device size, both species, and the
septum crossing settings. The live window shows the left species in pink and
the right species in green; a crossing summary is printed at the end.
`docs/source/examples/dual_trench_preview.py` saves still pictures instead
(no window), and `docs/source/examples/dual_trench_movie.py [OUT.mp4] [FRAMES]`
renders an MP4 movie with the same settings (needs `ffmpeg`).

## The pieces

### 1. Device: `DualTrenchGeometrySpec`

```python
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec

scale = resize_amount / pix_mic_conv          # simulation pixels per µm
geometry = DualTrenchGeometrySpec(
    width=1.45 * scale,                       # each channel
    trench_length=14.25 * scale,
    septum_thickness=1.0 * scale,
)
```

- **Sizes are in simulation pixels**, not microns: multiply by `scale`.
  `Simulation(geometry=...)` uses the geometry as given.
- Coordinates: septum centred on x = 0, channels mirror images, closed ends at
  the top (y = 0), shared open end at the bottom.

### 2. Species: `Species` (in microns)

```python
from SyMBac.physics.species import Species

e_coli = Species("E. coli", cell_width=1.0, cell_max_length=3.0, max_bend_angle=0.05)
b_subtilis = Species("B. subtilis", cell_width=0.8, cell_max_length=4.5, growth_speed=0.8)
overrides = b_subtilis.config_overrides(pix_mic_conv, resize_amount)
```

| Setting | Meaning |
|---|---|
| `cell_width`, `cell_max_length` | Width and length at division (µm) |
| `max_length_std`, `width_std` | Variation (µm); `None` keeps the simulation's |
| `growth_speed` | Relative to SyMBac's default growth rule (1.0 = default) |
| `max_bend_angle` | Bend allowed per joint (radians); larger = floppier |
| `bend_stiffness` | Resistance to bending past that, relative to default |

Conversions match `Simulation`'s own (checked by `tests/test_species.py`).
Each cell's species lives in its `CellConfig.SPECIES`, and daughters inherit
their mother's settings, so a species keeps its physics across generations.

### 3. Seeding both channels

`Simulation` seeds the left channel from its own cell arguments; a hook seeds
the right one.

```python
from SyMBac.physics.dual_trench_species import seed_right_channel

Simulation(
    ...,
    cell_width=1.0, cell_max_length=3.0,               # left species, as usual
    geometry=geometry,
    cell_config_overrides=e_coli.config_overrides(pix_mic_conv, resize_amount),
    extra_hooks={"post_init": [seed_right_channel(
        geometry, species=b_subtilis.name, config_overrides=overrides)]},
)
```

### 4. Septum crossings: `SeptumCrossing`

```python
from SyMBac.physics.septum_crossing import SeptumCrossing

crossing = SeptumCrossing(geometry, permeability=0.002, push_strength=10,
                          crossing_frames=3, give_up_frames=10, seed=0)
Simulation(..., extra_hooks=crossing.extra_hooks(post_init=[seed_right_channel(...)]))
```

How it works (A8–A10):

1. Cells pressing on the septum try to climb it: chance per frame =
   `permeability` x (their press / a typical press). Cells not touching it never try.
2. A climbing cell passes through the septum and is pushed sideways, at most
   `push_strength` x a typical press; unobstructed it takes `crossing_frames`.
3. Once its centre is past the septum's middle it is committed and drops to
   the far side. Not past it within `give_up_frames`, it falls back.
4. A committed cell whose far side does not yield balances on the barrier
   until space opens. Every frame is recorded, so cells appear part-way across.

| Setting | Effect of raising it |
|---|---|
| `permeability` | More attempts (`0` = sealed) |
| `push_strength` | More attempts succeed; more squeezing between cells |
| `crossing_frames` | Slower crossings, more frames part-way |
| `give_up_frames` | Climbers persist longer before falling back (`None` = never) |

All are placeholders until real crossing data is available (Q1–Q6).

### 5. Custom hooks: `Simulation(extra_hooks=...)`

Keys: `post_init`, `pre_cell_grow`, `post_cell_grow`, `post_division`,
`post_step` (passed to the physics engine), and `post_frame` (run by
`Simulation` once per frame, after lysis and jitter, before cells are
recorded). Your hooks run after SyMBac's own for the same event.

## Analysing a run

```python
from SyMBac.physics.septum_crossing import wrong_channel_counts, classify_channel
import pandas as pd

counts = wrong_channel_counts(sim.cell_timeseries, geometry)   # per frame and species
events = pd.DataFrame(crossing.events)                         # start/commit/give_up/finish/...
```

- `counts` columns: `frame`, `species`, `total`, `in_home_channel`,
  `crossing` (part-way), `in_other_channel`. Home channels are where each
  species starts.
- Every recorded cell (`CellSnapshot`) has `.species`.
  `classify_channel(snapshot, geometry)` says `"left"`, `"right"` or `"crossing"`.
- `crossing.events[...].frame` is the `Simulation` frame index; the recorded
  frame is `frame - 2` (the first two frames are warm-up).
- SyMBac's lineage table includes `species`, and the GEFF export adds a
  `species` property when cells are labelled.

## Gotchas

- Geometry in pixels, `Species` in microns (see above).
- The left species is set twice: `Simulation`'s micron arguments and
  `cell_config_overrides`. Keep them the same numbers.
- Fix `np.random.seed(...)` and `SeptumCrossing(seed=...)` for repeatable runs.
- The full test suite takes about a minute; `pytest tests -q -k "not leaky and not sealed"`
  skips the long simulation tests.

## Not done yet

- **Rendering cells over the septum** (step 5b): SyMBac's `Renderer`
  currently erases cell pixels outside the fluid, so synthetic microscope
  images cut off cells on the septum. The live viewer and preview script show
  them correctly. On hold until real images are available (Q4).
- Crossing rates, septum size and strain settings need real data (Q1–Q6;
  meeting questions in `docs/dual_trench_notes.md`).
