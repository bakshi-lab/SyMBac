# Dual-trench simulations: user guide

Two mother-machine channels side by side, separated by a PDMS septum, each
seeded with its own species. Cells can cross the septum at a tunable rate. Design decisions and open questions are in
`docs/dual_trench_notes.md` (referred to below as A1, Q1, ...).

## Quick start

```bash
conda activate symbac
python docs/source/examples/dual_trench_live.py        # 300 frames; add a number to change
```

All settings are at the top of that file: device size, both species, and the
septum leak fraction. The live window shows the left species in pink and the
right species in green; a crossover summary is printed at the end.
`docs/source/examples/dual_trench_preview.py` saves still pictures instead
(no window), and `docs/source/examples/dual_trench_movie.py [OUT.mp4] [FRAMES]`
renders an MP4 movie with the same settings (needs `ffmpeg`), and
`docs/source/examples/dual_trench_render.py [OUT.png] [FRAMES]` saves synthetic
phase-contrast images with species-coloured labels (needs `jax` and `chromatix`).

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

### 4. Septum crossovers: `CentroidCrossover`

```python
from SyMBac.physics.centroid_crossover import CentroidCrossover

crossover = CentroidCrossover(geometry, leak_fraction=0.05, seed=0)
Simulation(..., extra_hooks=crossover.extra_hooks(post_init=[seed_right_channel(...)]))
```

A simple model for training images: crossovers happen at a tunable rate, but
how a cell crosses is not meant to be realistic (A13–A15). In the real device
the septum is a ramp between two quarter-pipe channels, and cells hop over
only into free space, for example after phage lysis empties the neighbouring
channel.

1. Each newborn cell is **able to cross** with chance `leak_fraction`. The
   two seed cells roll once, and both parts of every division roll again.
2. **Occupancy gate**: once per frame, an able cell is let through the septum
   only while the far channel beside it is empty (no part of another cell
   past the midline within its length plus one cell width either end). The
   septum then does not collide with it, but nothing pushes it: it crosses
   only when crowding shoves it sideways. A cell part-way across stays let
   through.
3. **Centroid check**: once a cell is wholly on the far side of the midline,
   it turns solid to the septum again and stays there. A crossover is
   counted when a cell settles on the other side from where it last settled,
   so a wobble across the midline counts once.

Packed channels leave no free space, so **crossovers need gaps**. Turn on
lysis (`Simulation(lysis_p=...)`) to open them. In one 200-frame run:

| `leak_fraction` | `lysis_p` | Crossovers | Cells in the wrong channel |
|---|---|---|---|
| any | 0 | 0 | 0% |
| 0.2 | 0.005 | 0 | 0% |
| 1.0 | 0.005 | 5 | ~35% (crossers took over the emptied channel) |

**Pinned:** `SyMBac.physics.septum_crossing.SeptumCrossing` is an earlier,
pressure-driven climbing model. It is kept unchanged but no longer used by
the examples, because in packed channels crossing cells get stuck on the
septum (see "Observed: septum too permeable" in the notes).

### 5. Custom hooks: `Simulation(extra_hooks=...)`

Keys: `post_init`, `pre_cell_grow`, `post_cell_grow`, `post_division`,
`post_step` (passed to the physics engine), and `post_frame` (run by
`Simulation` once per frame, after lysis and jitter, before cells are
recorded). Your hooks run after SyMBac's own for the same event.

## Analysing a run

```python
from SyMBac.physics.centroid_crossover import centroid_channel
import pandas as pd

events = pd.DataFrame(crossover.events)    # frame, cell_id, species, from_channel, to_channel, y
crossover.crossover_rate                   # crossovers per cell per frame
centroid_channel(snapshot, geometry)       # "left" or "right", for any recorded cell
```

- Every recorded cell (`CellSnapshot`) has `.species`, so the fraction of
  cells in the wrong channel is a count over `sim.cell_timeseries` (the
  playground prints it).
- `crossover.events[...].frame` is the `Simulation` frame index; the recorded
  frame is `frame - 2` (the first two frames are warm-up).
- `SyMBac.physics.septum_crossing` also has `classify_channel` and
  `wrong_channel_counts`, which add a third "crossing" class for cells
  part-way over the septum.
- SyMBac's lineage table includes `species`, and the GEFF export adds a
  `species` property when cells are labelled.

## Gotchas

- Geometry in pixels, `Species` in microns (see above).
- The left species is set twice: `Simulation`'s micron arguments and
  `cell_config_overrides`. Keep them the same numbers.
- Fix `np.random.seed(...)` and `CentroidCrossover(seed=...)` for repeatable runs.
- The full test suite takes about a minute; `pytest tests -q -k "not leaky and not sealed"`
  skips the long simulation tests.

## Not done yet

- **Rendering**: cells over the septum are rendered whole (step 5b), but
  drawn like any other cell. Real ones on the ramp may look defocused or
  dimmer (A16). `Renderer` needs a real dual-trench image to match; until
  then, SyMBac's sample single-trench image crops the output too narrow.
- Crossover rates, septum size and strain settings need real data (Q1–Q7;
  meeting questions in `docs/dual_trench_notes.md`). Q7: match on crossover
  events, or on the fraction of cells in the wrong channel?
