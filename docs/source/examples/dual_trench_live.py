"""Dual-trench playground: two species, a leaky septum, SyMBac's live viewer.

Change the settings in the block below and rerun. The left channel holds the
left species, the right channel the right species. Crossovers use the simple
centroid model (``CentroidCrossover``); set ``LEAK_FRACTION = 0`` for a sealed
septum. When the run ends, a crossover summary is printed. See
``docs/dual_trench_guide.md`` for what each setting means.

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
from SyMBac.physics.centroid_crossover import CentroidCrossover, centroid_channel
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

# Septum crossovers (design notes A13-A15 and the occupancy gate): cells hop only
# into free space, so crossovers need lysis to open gaps.
LEAK_FRACTION = 1.0  # chance a newborn cell is able to cross; 0 seals the septum
LYSIS_P = 0.01  # chance per cell per frame of lysis (stand-in for phage); 0 = none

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
crossover = CentroidCrossover(geometry, leak_fraction=LEAK_FRACTION, seed=SEED)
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
    lysis_p=LYSIS_P,
    save_dir=tempfile.mkdtemp(prefix="dual_trench_"),
    geometry=geometry,
    cell_config_overrides=SPECIES_LEFT.config_overrides(PIX_MIC_CONV, RESIZE),
    extra_hooks=crossover.extra_hooks(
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
HOME = {SPECIES_LEFT.name: "left", SPECIES_RIGHT.name: "right"}
rows = [(snap.species, centroid_channel(snap, geometry) != HOME[snap.species])
        for frame in sim.cell_timeseries for snap in frame]
cells = pd.DataFrame(rows, columns=["species", "wrong_channel"])
events = pd.DataFrame(crossover.events)
print(f"\nRecorded {len(sim.cell_timeseries)} frames; saved to {sim.save_dir}")
print(f"Crossovers: {len(events)} ({crossover.crossover_rate:.4f} per cell per frame)")
if len(events):
    print(events.groupby(["species", "from_channel", "to_channel"]).size().to_string())
print("\nFraction of cell-frames in the wrong channel (centroid):")
print(cells.groupby("species").wrong_channel.agg(["sum", "count", "mean"]).to_string())
