"""Render a dual-trench simulation to an MP4 movie (and a PNG still of the last frame).

Same settings block as ``dual_trench_live.py``: two species in microns and
centroid-model crossovers (``LEAK_FRACTION``; 0 seals the septum). Cells are drawn as the live viewer draws them, in
the soft PiYG palette, with a frame counter and a species legend. Requires
``ffmpeg`` on the PATH. Run from the repository root:

    python docs/source/examples/dual_trench_movie.py [OUT.mp4] [FRAMES]
"""
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from matplotlib import font_manager
from matplotlib.colors import to_rgb
from PIL import Image, ImageDraw, ImageFont

from SyMBac.live_viewer import WALL_VALUE, render_live_frame_image, species_value
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.physics.microfluidic_geometry import GeometryLayout
from SyMBac.physics.centroid_crossover import CentroidCrossover
from SyMBac.physics.species import Species
from SyMBac.simulation import Simulation

# --- Settings ------------------------------------------------------------------
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "dual_trench_movie.mp4")
FRAMES = int(sys.argv[2]) if len(sys.argv) > 2 else 240
FPS = 15
ZOOM = 1.5  # output pixels per simulation pixel
SEED = 0

PIX_MIC_CONV, RESIZE = 0.065, 3
CHANNEL_WIDTH, TRENCH_LENGTH, SEPTUM_THICKNESS = 1.45, 14.25, 1.0  # µm
SPECIES_LEFT = Species("A", cell_width=1.1, cell_max_length=6.65, max_length_std=0.3, width_std=0.05,
                       max_bend_angle=0.005)
SPECIES_RIGHT = Species("B", cell_width=1.0, cell_max_length=5.0, max_length_std=0.3, width_std=0.05,
                        max_bend_angle=0.02, growth_speed=0.8)
LEAK_FRACTION = 1.0  # chance a newborn cell is able to cross; 0 seals the septum (notes A13-A15)
LYSIS_P = 0.01  # lysis per cell per frame; opens the gaps that crossovers need

COLOURS = {"background": "#F7F7F6", "walls": "#D1D1D6", "text": "#555555",
           SPECIES_LEFT.name: "#e897c4", SPECIES_RIGHT.name: "#9acd61"}

if shutil.which("ffmpeg") is None:
    sys.exit("ffmpeg not found on PATH.")

# --- Simulate ------------------------------------------------------------------
np.random.seed(SEED)
scale = RESIZE / PIX_MIC_CONV
geometry = DualTrenchGeometrySpec(
    width=CHANNEL_WIDTH * scale, trench_length=TRENCH_LENGTH * scale, septum_thickness=SEPTUM_THICKNESS * scale
)
crossover = CentroidCrossover(geometry, leak_fraction=LEAK_FRACTION, seed=SEED)
sim = Simulation(
    trench_length=TRENCH_LENGTH, trench_width=CHANNEL_WIDTH,
    cell_width=SPECIES_LEFT.cell_width, cell_max_length=SPECIES_LEFT.cell_max_length,
    max_length_std=SPECIES_LEFT.max_length_std or 0.0, width_std=SPECIES_LEFT.width_std or 0.0,
    sim_length=FRAMES, pix_mic_conv=PIX_MIC_CONV, resize_amount=RESIZE, gravity=0, phys_iters=15, lysis_p=LYSIS_P,
    save_dir=tempfile.mkdtemp(prefix="dual_trench_movie_"), geometry=geometry,
    cell_config_overrides=SPECIES_LEFT.config_overrides(PIX_MIC_CONV, RESIZE),
    extra_hooks=crossover.extra_hooks(post_init=[seed_right_channel(
        geometry, species=SPECIES_RIGHT.name, config_overrides=SPECIES_RIGHT.config_overrides(PIX_MIC_CONV, RESIZE))]),
)
sim.run_simulation(show_window=False)

# --- Draw frames ---------------------------------------------------------------
layout = GeometryLayout(geometry)
shape = layout.preview_shape
walls = render_live_frame_image([], geometry.preview_primitives(layout), shape)
lut = np.empty((256, 3), dtype=np.uint8)
lut[:] = np.round(np.array(to_rgb(COLOURS["background"])) * 255)
lut[WALL_VALUE] = np.round(np.array(to_rgb(COLOURS["walls"])) * 255)
for species in (SPECIES_LEFT, SPECIES_RIGHT):
    lut[species_value(species.name)] = np.round(np.array(to_rgb(COLOURS[species.name])) * 255)

width = int(round(shape[1] * ZOOM)) // 2 * 2  # H.264 needs even dimensions
height = int(round(shape[0] * ZOOM)) // 2 * 2
legend_height = 40
HELVETICA_LIKE = ["Nimbus Sans", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"]
FONT_FILE = font_manager.findfont(font_manager.FontProperties(family=HELVETICA_LIKE))
font = ImageFont.truetype(FONT_FILE, 16)


def draw(frame_index, snapshots):
    cells = [(s.segment_positions, s.segment_radii, species_value(s.species)) for s in snapshots]
    image = render_live_frame_image(cells, [], shape)
    image = np.where(image > 0, image, walls)  # cells over walls, walls over background
    picture = Image.fromarray(lut[image]).resize((width, height), Image.LANCZOS)
    canvas = Image.new("RGB", (width, height + legend_height), COLOURS["background"])
    canvas.paste(picture, (0, 0))
    pen = ImageDraw.Draw(canvas)
    pen.text((10, 8), f"frame {frame_index}", fill=COLOURS["text"], font=font)
    x = 10
    for species in (SPECIES_LEFT, SPECIES_RIGHT):
        y = height + 12
        pen.rounded_rectangle((x, y, x + 16, y + 16), radius=4, fill=COLOURS[species.name])
        label = f"species {species.name}"
        pen.text((x + 22, y - 1), label, fill=COLOURS["text"], font=font)
        x += 22 + int(pen.textlength(label, font=font)) + 24
    return canvas


OUT.parent.mkdir(parents=True, exist_ok=True)
ffmpeg = subprocess.Popen(
    ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
     "-s", f"{width}x{height + legend_height}", "-r", str(FPS), "-i", "-",
     "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", "-movflags", "+faststart", str(OUT)],
    stdin=subprocess.PIPE,
)
for index, snapshots in enumerate(sim.cell_timeseries):
    frame = draw(index, snapshots)
    ffmpeg.stdin.write(frame.tobytes())
ffmpeg.stdin.close()
if ffmpeg.wait() != 0:
    sys.exit("ffmpeg failed.")
frame.save(OUT.with_suffix(".png"))
print(f"Saved {OUT} ({len(sim.cell_timeseries)} frames, {len(sim.cell_timeseries) / FPS:.0f} s at {FPS} fps) "
      f"and {OUT.with_suffix('.png')}")
print(f"Crossovers: {len(crossover.events)} ({crossover.crossover_rate:.4f} per cell per frame)")
