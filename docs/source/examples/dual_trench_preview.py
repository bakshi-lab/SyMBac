"""Visual check of the dual-trench geometry, before and after a short simulation.

A development aid, not a standard SyMBac output: the plots are custom
matplotlib figures. Only the cells-only image (``draw_simulation_OPL``) and
the fluid mask (``interior_mask``) come from SyMBac itself. For the live view,
see ``dual_trench_live.py``.

Builds a :class:`DualTrenchGeometrySpec` from micron sizes, then saves:

* ``dual_trench_geometry.png``: the device alone (walls at true thickness, fluid,
  seed position), in the spec's local coordinates.
* ``dual_trench_frame.png``: the last simulated frame (cells only, no microscope
  optics) with the device outline overlaid.
* ``dual_trench_mask.png``: the device's fluid mask on the same canvas.

Only the left channel is seeded at this stage. Run from the repository root:

    python docs/source/examples/dual_trench_preview.py [OUT_DIR] [FRAMES]
"""
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from SyMBac.live_viewer import render_live_frame_image
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.microfluidic_geometry import GeometryLayout
from SyMBac.simulation import Simulation

OUT_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "dual_trench_preview_output")
FRAMES = int(sys.argv[2]) if len(sys.argv) > 2 else 200
OUT_DIR.mkdir(parents=True, exist_ok=True)
np.random.seed(0)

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
fluid = spec.interior_mask(layout, shape)
rgb = np.ones(shape + (3,))
rgb[fluid] = (0.75, 0.87, 1.0)
rgb[walls] = (0.35, 0.35, 0.35)

x0, y0 = layout.world_offset  # pixel = local + offset
extent = (-x0, shape[1] - x0, shape[0] - y0, -y0)  # axes in local coordinates, y down
seed_radius = cell_width_um * scale / 2
seed_x, seed_y = spec.seed_cell_local_position(seed_radius)
left_c, right_c = spec.channel_centres

fig, ax = plt.subplots(figsize=(5, 9))
ax.imshow(rgb, extent=extent)
ax.plot(seed_x, seed_y, "r*", ms=14, label="seed (species A)")
for x, text in ((left_c, "left\nspecies A"), (right_c, "right\nspecies B")):
    ax.text(x, spec.open_end_y * 0.55, text, ha="center", va="center", fontsize=9)
ax.annotate("septum", (0, spec.open_end_y * 0.3), (right_c * 2.2, spec.open_end_y * 0.3),
            arrowprops=dict(arrowstyle="->"), va="center")
ax.axhline(spec.open_end_y, ls="--", c="k", lw=0.8)
ax.text(extent[1], spec.open_end_y, " open end", va="bottom", ha="right", fontsize=8)
ax.set_xlabel("local x (px)")
ax.set_ylabel("local y (px)")
ax.set_title(f"Dual trench: channel {channel_width_um} µm, septum {septum_um} µm")
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig(OUT_DIR / "dual_trench_geometry.png", dpi=150)
plt.close(fig)

# --- 2. Short simulation ------------------------------------------------------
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
)
sim.run_simulation(show_window=False)
sim.draw_simulation_OPL(label_masks=True)

scene = sim.OPL_scenes[-1]
geometry, sim_layout = sim.ensure_geometry_layout()
mask = geometry.interior_mask(sim_layout, scene.shape, sim.offset)
row_start, row_stop, col_start, col_stop = geometry.scene_window(sim_layout, sim.offset)
if row_stop > scene.shape[0] or col_stop > scene.shape[1]:
    print(
        f"WARNING: device window rows {row_start}:{row_stop}, cols {col_start}:{col_stop} "
        f"extends past the cell canvas {scene.shape}; the rendered device will be cropped."
    )

fig, ax = plt.subplots(figsize=(5, 9))
ax.imshow(scene, cmap="gray")
ax.contour(mask, levels=[0.5], colors="deepskyblue", linewidths=0.8)
ax.set_title(f"Frame {len(sim.OPL_scenes) - 1}: {len(sim.cell_timeseries[-1])} cells")
ax.axis("off")
fig.tight_layout()
fig.savefig(OUT_DIR / "dual_trench_frame.png", dpi=150)
plt.close(fig)
plt.imsave(OUT_DIR / "dual_trench_mask.png", mask, cmap="gray")
print(f"Saved images to {OUT_DIR.resolve()}")
