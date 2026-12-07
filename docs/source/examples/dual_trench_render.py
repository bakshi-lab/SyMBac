"""Render synthetic phase-contrast and fluorescence images of a dual-trench simulation, with labels.

Same settings block as ``dual_trench_live.py`` (two species, centroid crossovers,
lysis). The septum width is drawn at random from ``SEPTUM_RANGE`` for each run (the
real devices are 0.9-1.3 µm). Simulates, renders a few frames with SyMBac's
``Renderer``, and saves a gallery PNG with three rows: phase contrast, fluorescence
(every cell fluorescent), and labels coloured by species (soft PiYG: pink = left
species, green = right species). Both images of a frame share the same label mask. No
window is opened. Run from the repository root:

    python docs/source/examples/dual_trench_render.py [OUT.png] [FRAMES]

Until real dual-trench images are available, the "real" image used for intensity
matching is SyMBac's sample single-trench *E. coli* phase-contrast image, stitched side
by side so it is wide enough for both channels. So intensities are only roughly right.
There is no fluorescence sample, so the fluorescence images are not histogram matched;
they only take the stand-in's shape and brightness scale.
"""
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb

from SyMBac.misc import get_sample_images
from SyMBac.physics.centroid_crossover import CentroidCrossover
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.physics.microfluidic_geometry import GeometryLayout
from SyMBac.physics.species import Species
from SyMBac.PSF import Camera, PSF_generator
from SyMBac.renderer import Renderer
from SyMBac.simulation import Simulation

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Nimbus Sans", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"]  # Helvetica-like

# --- Settings ------------------------------------------------------------------
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "dual_trench_render.png")
FRAMES = int(sys.argv[2]) if len(sys.argv) > 2 else 300
N_IMAGES = 8  # frames to render, spread over the run (plus the ones with most cell over the septum)
SEED = 0

PIX_MIC_CONV, RESIZE = 0.065, 3
CHANNEL_WIDTH, TRENCH_LENGTH = 1.45, 14.25  # µm
SEPTUM_RANGE = (0.9, 1.3)  # µm; one width is drawn per run
SPECIES_LEFT = Species("A", cell_width=1.1, cell_max_length=6.65, max_length_std=0.3, width_std=0.05,
                       max_bend_angle=0.005)
SPECIES_RIGHT = Species("B", cell_width=1.0, cell_max_length=5.0, max_length_std=0.3, width_std=0.05,
                        max_bend_angle=0.02, growth_speed=0.8)
LEAK_FRACTION = 1.0  # chance a newborn cell is able to cross; 0 seals the septum
LYSIS_P = 0.01  # lysis per cell per frame; opens the gaps that crossovers need

# Optics (from SyMBac's simple_mother_machine example; not yet fitted to real data)
PSF_SETTINGS = dict(radius=50, wavelength=0.75, NA=1.2, n=1.3, apo_sigma=20, mode="phase contrast", condenser="Ph3")
FLUO_PSF_SETTINGS = dict(radius=50, wavelength=0.65, NA=1.45, n=1.518, apo_sigma=None, mode="simple fluo")

COLOURS = {"background": "#F7F7F6", "text": "#555555", SPECIES_LEFT.name: "#e897c4", SPECIES_RIGHT.name: "#9acd61"}

# --- Simulate ------------------------------------------------------------------
np.random.seed(SEED)
SEPTUM_THICKNESS = float(np.random.default_rng(SEED).uniform(*SEPTUM_RANGE))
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
    save_dir=tempfile.mkdtemp(prefix="dual_trench_render_"), geometry=geometry,
    cell_config_overrides=SPECIES_LEFT.config_overrides(PIX_MIC_CONV, RESIZE),
    extra_hooks=crossover.extra_hooks(post_init=[seed_right_channel(
        geometry, species=SPECIES_RIGHT.name, config_overrides=SPECIES_RIGHT.config_overrides(PIX_MIC_CONV, RESIZE))]),
)
sim.run_simulation(show_window=False)
sim.draw_simulation_OPL(label_masks=True)

# --- Choose frames ---------------------------------------------------------------
layout = GeometryLayout(geometry)


def segments_over_septum(snapshots):
    """Most segment centres of any one cell within the septum strip (plus a small margin)."""
    most = 0
    for snap in snapshots:
        x = layout.to_local_points(np.asarray(snap.segment_positions, dtype=float))[:, 0]
        most = max(most, int(np.sum(np.abs(x) < geometry.septum_thickness / 2 + 2)))
    return most


over = np.array([segments_over_septum(frame) for frame in sim.cell_timeseries])
spread = np.linspace(min(20, len(over) - 1), len(over) - 1, max(N_IMAGES - 2, 1)).astype(int)
frames = sorted(set(spread.tolist() + np.argsort(over)[::-1][:2].tolist()))
species_of = {snap.mask_label: snap.species for frame in sim.cell_timeseries for snap in frame}

# --- Render ----------------------------------------------------------------------
psf = PSF_generator(resize_amount=RESIZE, pix_mic_conv=PIX_MIC_CONV, **PSF_SETTINGS)
psf.calculate_PSF()
sample = get_sample_images()["E. coli 100x"]
width_needed = int(np.ceil(layout.preview_shape[1] / RESIZE)) + 20  # the output is cropped to the real image's shape
stand_in = np.hstack([sample] * int(np.ceil(width_needed / sample.shape[1])))[:, :width_needed]
camera = Camera(baseline=100, sensitivity=2.9, dark_noise=8)
renderer = Renderer(simulation=sim, PSF=psf, real_image=stand_in, camera=camera)
fluo_psf = PSF_generator(resize_amount=RESIZE, pix_mic_conv=PIX_MIC_CONV, **FLUO_PSF_SETTINGS)
fluo_psf.calculate_PSF()
fluo_renderer = Renderer(simulation=sim, PSF=fluo_psf, real_image=stand_in, camera=camera)

fig, axes = plt.subplots(3, len(frames), figsize=(1.9 * len(frames), 14), facecolor=COLOURS["background"],
                         squeeze=False)
for column, frame in enumerate(frames):
    np.random.seed(SEED + column)
    image, mask = renderer.render_synthetic(scene_no=frame, match_histogram=True)
    fluo, fluo_mask = fluo_renderer.render_synthetic(scene_no=frame, match_histogram=False, defocus=0.0)
    # The phase-contrast mask is used for both: SyMBac's fluorescence path skips the wall clipping,
    # so its mask can also keep slivers of cells pushed into the outer walls.
    print(f"frame {frame}: masks differ at {int(np.sum(mask != fluo_mask))} pixels")
    grey = np.repeat(image[..., None], 3, axis=2)
    overlay = grey.copy()
    for label in np.unique(mask[mask > 0]):
        colour = np.array(to_rgb(COLOURS.get(species_of.get(int(label)), COLOURS["text"])))
        overlay[mask == label] = 0.45 * grey[mask == label] + 0.55 * colour
    axes[0, column].imshow(image, cmap="gray")
    axes[1, column].imshow(fluo, cmap="gray")
    axes[2, column].imshow(overlay)
    axes[0, column].set_title(f"frame {frame}", fontsize=10, color=COLOURS["text"])
for axis in axes.ravel():
    axis.axis("off")
fig.text(0.5, 0.01, f"rows: synthetic phase contrast, synthetic fluorescence, labels (pink = species "
         f"{SPECIES_LEFT.name}, green = species {SPECIES_RIGHT.name})    septum {SEPTUM_THICKNESS:.2f} µm",
         ha="center", color=COLOURS["text"], fontsize=10)
fig.tight_layout(rect=(0, 0.025, 1, 1))
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=140, facecolor=fig.get_facecolor())
print(f"Saved {OUT} (septum {SEPTUM_THICKNESS:.2f} µm; frames {frames}; {len(crossover.events)} crossovers)")
