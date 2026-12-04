"""Visual check of a two-species dual-trench simulation.

A development aid, not a standard SyMBac output: the plots are custom
matplotlib figures. Only the cells-only image (``draw_simulation_OPL``) and
the fluid mask (``interior_mask``) come from SyMBac itself. For the live view,
see ``dual_trench_live.py``.

Species A is seeded in the left channel by ``Simulation``; species B is
seeded in the right channel by :func:`seed_right_channel`. Saves:

* ``dual_trench_geometry.png``: the device alone (walls at true thickness,
  seed positions), in the spec's local coordinates.
* ``dual_trench_frame.png``: the last simulated frame (cells only, no
  microscope optics), cells coloured by species, device outline overlaid.
* ``dual_trench_mask.png``: the device's fluid mask on the same canvas.

Colours use the soft PiYG palette (accessibility). Run from the repository root:

    python docs/source/examples/dual_trench_preview.py [OUT_DIR] [FRAMES]
"""
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D

from SyMBac.live_viewer import render_live_frame_image
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.physics.microfluidic_geometry import GeometryLayout
from SyMBac.simulation import Simulation

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Nimbus Sans", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"]  # Helvetica-like

OUT_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "dual_trench_preview_output")
FRAMES = int(sys.argv[2]) if len(sys.argv) > 2 else 200
OUT_DIR.mkdir(parents=True, exist_ok=True)
np.random.seed(0)

PALETTE = {"background": "#F7F7F6", "walls": "#D1D1D6", "A": "#e897c4", "B": "#9acd61"}

# Sizes in microns, as in the simple mother machine example. A custom geometry
# is used in simulation pixels, so convert with the same scale Simulation uses.
PIX_MIC_CONV, RESIZE = 0.065, 3
scale = RESIZE / PIX_MIC_CONV
channel_width_um, trench_length_um, septum_um = 1.45, 14.25, 1.0
cell_width_um, cell_max_length_um = 1.1, 6.65

spec = DualTrenchGeometrySpec(
    width=channel_width_um * scale,
    trench_length=trench_length_um * scale,
    septum_thickness=septum_um * scale,
)

# --- 1. Geometry alone --------------------------------------------------------
layout = GeometryLayout(spec)
shape = layout.preview_shape
walls = render_live_frame_image([], spec.preview_primitives(layout), shape) > 0
rgb = np.empty(shape + (3,))
rgb[:] = to_rgb(PALETTE["background"])
rgb[walls] = to_rgb(PALETTE["walls"])

x0, y0 = layout.world_offset  # pixel = local + offset
extent = (-x0, shape[1] - x0, shape[0] - y0, -y0)  # axes in local coordinates, y down
seed_radius = cell_width_um * scale / 2

fig, ax = plt.subplots(figsize=(5, 9))
fig.patch.set_facecolor(PALETTE["background"])
ax.imshow(rgb, extent=extent)
for channel, species in (("left", "A"), ("right", "B")):
    x, y = spec.seed_cell_local_position(seed_radius, channel=channel)
    ax.plot(x, y, "o", ms=12, color=PALETTE[species], label=f"seed, species {species}")
    ax.text(x, spec.open_end_y * 0.55, f"{channel}\nspecies {species}", ha="center", va="center", fontsize=9)
ax.annotate("septum", (0, spec.open_end_y * 0.3), (spec.channel_centres[1] * 2.2, spec.open_end_y * 0.3),
            arrowprops=dict(arrowstyle="->", color="0.4"), va="center", color="0.3")
ax.axhline(spec.open_end_y, ls="--", c="0.6", lw=0.8)
ax.text(extent[1], spec.open_end_y, " open end", va="bottom", ha="right", fontsize=8, color="0.3")
ax.set_xlabel("local x (px)")
ax.set_ylabel("local y (px)")
ax.set_title(f"Dual trench: channel {channel_width_um} µm, septum {septum_um} µm")
ax.legend(loc="lower right", fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(OUT_DIR / "dual_trench_geometry.png", dpi=150, facecolor=fig.get_facecolor())
plt.close(fig)

# --- 2. Short two-species simulation -------------------------------------------
sim = Simulation(
    trench_length=trench_length_um,  # required, but the custom geometry sets the shape
    trench_width=channel_width_um,
    cell_max_length=cell_max_length_um,
    cell_width=cell_width_um,
    sim_length=FRAMES,
    pix_mic_conv=PIX_MIC_CONV,
    gravity=0,
    phys_iters=15,
    max_length_std=0.0,
    width_std=0.0,
    lysis_p=0.0,
    save_dir=tempfile.mkdtemp(),
    resize_amount=RESIZE,
    geometry=spec,
    cell_config_overrides={"SPECIES": "A"},
    extra_hooks={"post_init": [seed_right_channel(spec, species="B")]},
)
sim.run_simulation(show_window=False)
sim.draw_simulation_OPL(label_masks=True)

scene, labels = sim.OPL_scenes[-1], sim.masks[-1]
geometry, sim_layout = sim.ensure_geometry_layout()
fluid = geometry.interior_mask(sim_layout, scene.shape, sim.offset)
row_start, row_stop, col_start, col_stop = geometry.scene_window(sim_layout, sim.offset)
if row_stop > scene.shape[0] or col_stop > scene.shape[1]:
    print(
        f"WARNING: device window rows {row_start}:{row_stop}, cols {col_start}:{col_stop} "
        f"extends past the cell canvas {scene.shape}; the rendered device will be cropped."
    )

# Colour each cell by its species, shaded by optical path length.
last_frame = sim.cell_timeseries[-1]
frame_rgb = np.empty(scene.shape + (3,))
frame_rgb[:] = to_rgb(PALETTE["background"])
shade = np.clip(scene / max(float(scene.max()), 1e-12), 0.0, 1.0)[..., None]
for snap in last_frame:
    cell_pixels = labels == snap.mask_label
    colour = np.array(to_rgb(PALETTE[snap.species]))
    background = np.array(to_rgb(PALETTE["background"]))
    frame_rgb[cell_pixels] = (background + (colour - background) * (0.35 + 0.65 * shade))[cell_pixels]
counts = {species: sum(snap.species == species for snap in last_frame) for species in ("A", "B")}

fig, ax = plt.subplots(figsize=(5, 9))
fig.patch.set_facecolor(PALETTE["background"])
ax.imshow(frame_rgb)
ax.contour(fluid, levels=[0.5], colors=PALETTE["walls"], linewidths=1.5)
margin = 40  # show the device plus a little of the canvas around it
ax.set_xlim(max(col_start - margin, 0), min(col_stop + margin, scene.shape[1]))
ax.set_ylim(min(row_stop + 4 * margin, scene.shape[0]), max(row_start - margin, 0))
ax.set_title(f"Frame {len(sim.OPL_scenes) - 1}: {counts['A']} species A, {counts['B']} species B")
ax.legend(
    handles=[Line2D([], [], marker="o", ls="", ms=9, color=PALETTE[s], label=f"species {s}") for s in ("A", "B")],
    loc="lower right", fontsize=8, frameon=False,
)
ax.axis("off")
fig.tight_layout()
fig.savefig(OUT_DIR / "dual_trench_frame.png", dpi=150, facecolor=fig.get_facecolor())
plt.close(fig)
plt.imsave(OUT_DIR / "dual_trench_mask.png", fluid, cmap="gray")
print(f"Last frame: {counts}. Saved images to {OUT_DIR.resolve()}")
