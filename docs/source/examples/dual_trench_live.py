"""Watch a dual-trench simulation in SyMBac's live viewer.

Same device as ``dual_trench_preview.py`` (sizes in microns, converted to
simulation pixels): species A in the left channel, species B in the right.

Requires pyqtgraph and a Qt binding. Run from the repository root:

    python docs/source/examples/dual_trench_live.py [FRAMES]

Close the window to stop early.

Colours: the user's soft PiYG palette (accessibility). Species A in soft
PiYG pink, species B in soft PiYG green, walls in light neutral grey,
off-white background.
"""
import sys
import tempfile

import numpy as np
from matplotlib.colors import to_rgb

import SyMBac.live_viewer as live_viewer
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.simulation import Simulation


def _rgb255(hex_colour):
    return tuple(round(c * 255) for c in to_rgb(hex_colour))


# Soft PiYG palette: cells from PiYG at 0.25 / 0.75, light neutral walls.
PALETTE = {
    "background": _rgb255("#F7F7F6"),
    "walls": _rgb255("#D1D1D6"),
    "A": _rgb255("#e897c4"),
    "B": _rgb255("#9acd61"),
}


def piyg_lookup_table():
    """Colour table for the viewer's frame: background, walls, then one colour per species."""
    lut = np.empty((256, 3), dtype=np.uint8)
    lut[:] = PALETTE["background"]
    lut[live_viewer.WALL_VALUE] = PALETTE["walls"]
    for species in ("A", "B"):
        lut[live_viewer.species_value(species)] = PALETTE[species]
    return lut


class PiYGLiveViewer(live_viewer.LiveSimulationViewer):
    """The standard live viewer with the soft PiYG colour table."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        lut = piyg_lookup_table()
        self.image_item.setLookupTable(lut)
        self.image_item.setLevels([0, 255])
        self.window.setBackground(tuple(int(c) for c in lut[0]))


# run_simulation imports LiveSimulationViewer from this module when it opens the
# window, so swapping it here recolours the viewer without editing SyMBac.
live_viewer.LiveSimulationViewer = PiYGLiveViewer

FRAMES = int(sys.argv[1]) if len(sys.argv) > 1 else 300
np.random.seed(0)

PIX_MIC_CONV, RESIZE = 0.065, 3
scale = RESIZE / PIX_MIC_CONV
channel_width_um, trench_length_um, septum_um = 1.45, 14.25, 1.0

geometry = DualTrenchGeometrySpec(
    width=channel_width_um * scale,
    trench_length=trench_length_um * scale,
    septum_thickness=septum_um * scale,
)

sim = Simulation(
    trench_length=trench_length_um,  # required, but the custom geometry sets the shape
    trench_width=channel_width_um,
    cell_max_length=6.65,
    cell_width=1.1,
    sim_length=FRAMES,
    pix_mic_conv=PIX_MIC_CONV,
    gravity=0,
    phys_iters=15,
    max_length_std=0.0,
    width_std=0.0,
    lysis_p=0.0,
    save_dir=tempfile.mkdtemp(),
    resize_amount=RESIZE,
    geometry=geometry,
    cell_config_overrides={"SPECIES": "A"},
    extra_hooks={"post_init": [seed_right_channel(geometry, species="B")]},
)
sim.run_simulation(show_window=True)
