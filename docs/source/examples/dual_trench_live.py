"""Watch a dual-trench simulation in SyMBac's live viewer.

Same device as ``dual_trench_preview.py`` (sizes in microns, converted to
simulation pixels). Only the left channel is seeded at this stage.

Requires pyqtgraph and a Qt binding. Run from the repository root:

    python docs/source/examples/dual_trench_live.py [FRAMES]

Close the window to stop early.

Colours: the user's soft PiYG palette (accessibility). Cells in soft PiYG
pink (species A), walls in light neutral grey, off-white background.
"""
import sys
import tempfile

import numpy as np
from matplotlib.colors import to_rgb

import SyMBac.live_viewer as live_viewer
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.simulation import Simulation


def _rgb255(hex_colour):
    return tuple(round(c * 255) for c in to_rgb(hex_colour))


# Soft PiYG palette: cells from PiYG at 0.25 / 0.75, light neutral walls.
PALETTE = {
    "background": _rgb255("#F7F7F6"),
    "walls": _rgb255("#D1D1D6"),
    "species_a": _rgb255("#e897c4"),
    "species_b": _rgb255("#9acd61"),
}


def piyg_lookup_table():
    """Colour table for the viewer's greyscale frame (0 background, 96 walls, 255 cells)."""
    lut = np.empty((256, 3), dtype=np.uint8)
    lut[:] = PALETTE["background"]
    lut[96] = PALETTE["walls"]  # render_live_frame_image's default wall_value
    lut[255] = PALETTE["species_a"]  # every cell; the viewer cannot tell species apart
    return lut


class PiYGLiveViewer(live_viewer.LiveSimulationViewer):
    """The standard live viewer with a PiYG colour table."""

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
    geometry=DualTrenchGeometrySpec(
        width=channel_width_um * scale,
        trench_length=trench_length_um * scale,
        septum_thickness=septum_um * scale,
    ),
)
sim.run_simulation(show_window=True)
