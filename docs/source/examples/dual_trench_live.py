"""Dual-trench playground: two species, a leaky septum, SyMBac's live viewer.

Change the settings in the block below and rerun. The left channel holds the
left species, the right channel the right species; set ``PERMEABILITY = 0``
for a sealed septum. When the run ends, a summary of septum crossings is
printed. See ``docs/dual_trench_guide.md`` for what each setting means.

Requires pyqtgraph and a Qt binding. Run from the repository root:

    python docs/source/examples/dual_trench_live.py [FRAMES]

Close the window to stop early. Colours: the soft PiYG palette (left species
pink, right species green, light grey walls).
"""
import sys
import tempfile

import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb

import SyMBac.live_viewer as live_viewer
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.physics.septum_crossing import SeptumCrossing, wrong_channel_counts
from SyMBac.physics.species import Species
from SyMBac.simulation import Simulation

# --- Settings ------------------------------------------------------------------
FRAMES = int(sys.argv[1]) if len(sys.argv) > 1 else 300
SEED = 0
SHOW_WINDOW = True

# Imaging scale (as in the SyMBac example notebooks)
PIX_MIC_CONV, RESIZE = 0.065, 3  # µm per camera pixel, simulation upscaling

# Device, in µm
CHANNEL_WIDTH, TRENCH_LENGTH, SEPTUM_THICKNESS = 1.45, 14.25, 1.0

# Species, in µm (placeholders until real strain numbers are known)
SPECIES_LEFT = Species("A", cell_width=1.1, cell_max_length=6.65, max_length_std=0.3, width_std=0.05,
                       max_bend_angle=0.005)
SPECIES_RIGHT = Species("B", cell_width=1.0, cell_max_length=5.0, max_length_std=0.3, width_std=0.05,
                        max_bend_angle=0.02, growth_speed=0.8)

# Septum crossings (design notes A8-A10); PERMEABILITY = 0 seals the septum
PERMEABILITY = 0.0  # sealed for now (crossings paused, see notes); e.g. 0.002 to try them
PUSH_STRENGTH = 10.0  # how hard a climbing cell can shove, x a typical press
CROSSING_FRAMES = 3  # frames an unobstructed crossing takes
GIVE_UP_FRAMES = 10  # frames to get past the septum's middle before falling back

# --- Colours: soft PiYG palette ------------------------------------------------


def _rgb255(hex_colour):
    return tuple(round(c * 255) for c in to_rgb(hex_colour))


PALETTE = {
    "background": _rgb255("#F7F7F6"),
    "walls": _rgb255("#D1D1D6"),
    SPECIES_LEFT.name: _rgb255("#e897c4"),
    SPECIES_RIGHT.name: _rgb255("#9acd61"),
}


class PiYGLiveViewer(live_viewer.LiveSimulationViewer):
    """The standard live viewer, coloured by species with the soft PiYG palette."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        lut = np.empty((256, 3), dtype=np.uint8)
        lut[:] = PALETTE["background"]
        lut[live_viewer.WALL_VALUE] = PALETTE["walls"]
        for species in (SPECIES_LEFT, SPECIES_RIGHT):
            lut[live_viewer.species_value(species.name)] = PALETTE[species.name]
        self.image_item.setLookupTable(lut)
        self.image_item.setLevels([0, 255])
        self.window.setBackground(PALETTE["background"])


# run_simulation imports LiveSimulationViewer from this module when it opens the
# window, so swapping it here recolours the viewer without editing SyMBac.
live_viewer.LiveSimulationViewer = PiYGLiveViewer

# --- Simulation ----------------------------------------------------------------
np.random.seed(SEED)
scale = RESIZE / PIX_MIC_CONV  # simulation pixels per µm
geometry = DualTrenchGeometrySpec(
    width=CHANNEL_WIDTH * scale,
    trench_length=TRENCH_LENGTH * scale,
    septum_thickness=SEPTUM_THICKNESS * scale,
)
crossing = SeptumCrossing(
    geometry,
    permeability=PERMEABILITY,
    push_strength=PUSH_STRENGTH,
    crossing_frames=CROSSING_FRAMES,
    give_up_frames=GIVE_UP_FRAMES,
    seed=SEED,
)
sim = Simulation(
    trench_length=TRENCH_LENGTH,  # required, but the custom geometry sets the shape
    trench_width=CHANNEL_WIDTH,
    cell_width=SPECIES_LEFT.cell_width,
    cell_max_length=SPECIES_LEFT.cell_max_length,
    max_length_std=SPECIES_LEFT.max_length_std or 0.0,
    width_std=SPECIES_LEFT.width_std or 0.0,
    sim_length=FRAMES,
    pix_mic_conv=PIX_MIC_CONV,
    resize_amount=RESIZE,
    gravity=0,
    phys_iters=15,
    lysis_p=0.0,
    save_dir=tempfile.mkdtemp(prefix="dual_trench_"),
    geometry=geometry,
    cell_config_overrides=SPECIES_LEFT.config_overrides(PIX_MIC_CONV, RESIZE),
    extra_hooks=crossing.extra_hooks(
        post_init=[
            seed_right_channel(
                geometry,
                species=SPECIES_RIGHT.name,
                config_overrides=SPECIES_RIGHT.config_overrides(PIX_MIC_CONV, RESIZE),
            )
        ]
    ),
)
sim.run_simulation(show_window=SHOW_WINDOW)

# --- Summary -------------------------------------------------------------------
events = pd.DataFrame(crossing.events)
counts = wrong_channel_counts(sim.cell_timeseries, geometry)
print(f"\nRecorded {len(sim.cell_timeseries)} frames; saved to {sim.save_dir}")
print("Crossing events:", events.kind.value_counts().to_dict() if len(events) else "none")
totals = counts.groupby("species")[["total", "in_home_channel", "crossing", "in_other_channel"]].sum()
print("\nCell-frames per species (summed over all frames):")
print(totals.to_string())
print("\nLast frame:")
print(counts[counts.frame == counts.frame.max()].drop(columns="frame").to_string(index=False))
