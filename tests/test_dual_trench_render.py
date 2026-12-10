"""Rendering cells over the dual-trench septum (plan step 5b)."""
from types import SimpleNamespace

import numpy as np
import pytest

from SyMBac.drawing import draw_scene_from_segments
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.microfluidic_geometry import GeometryLayout, TrenchGeometrySpec
from SyMBac.renderer import Renderer

OFFSET = 30
MEDIA, CELL, DEVICE = 75.0, 1.7, 29.0


def _dual():
    spec = DualTrenchGeometrySpec(width=20.0, trench_length=80.0, septum_thickness=10.0)
    return spec, GeometryLayout(spec)


def _shape(layout):
    return int(layout.preview_shape[0]) + OFFSET, int(layout.preview_shape[1]) + OFFSET


def _render(spec, layout, local_x, mode="phase contrast", radius=4.0):
    """Render one upright cell centred at local x; return (scene, mask, rendered scene, rendered mask, no_cells)."""
    local = np.array([[local_x, 30.0 + i * 2.0] for i in range(10)])
    cells = [{"positions": layout.to_world_points(local), "radii": np.full(len(local), radius),
              "mask_label": 1, "cell_id": 1}]
    scene, mask = draw_scene_from_segments(cells, _shape(layout), OFFSET, label_masks=True)
    renderer = Renderer.__new__(Renderer)
    simulation = SimpleNamespace(offset=OFFSET)
    simulation.ensure_geometry_layout = lambda: (spec, layout)
    renderer.simulation = simulation
    renderer.PSF = SimpleNamespace(mode=mode)
    expanded_scene, expanded_no_cells, expanded_mask = renderer.generate_PC_OPL(
        scene, mask, MEDIA, CELL, DEVICE, y_border_expansion_coefficient=2, x_border_expansion_coefficient=2,
        defocus=0.0,
    )
    return scene, mask, expanded_scene, expanded_mask, expanded_no_cells


def test_cell_region_is_the_interior_plus_the_septum():
    spec, layout = _dual()
    shape = _shape(layout)
    interior = spec.interior_mask(layout, shape, OFFSET)
    region = spec.cell_region_mask(layout, shape, OFFSET)
    assert np.all(region[interior])  # contains the interior

    def pixel(lx, ly):
        wx, wy = layout.to_world_point((lx, ly))
        return int(round(wy + OFFSET)), int(round(wx + OFFSET))

    assert region[pixel(0.0, 50.0)] and not interior[pixel(0.0, 50.0)]  # septum middle
    outer = spec.width + spec.septum_thickness / 2.0 + 3.0
    assert not region[pixel(outer, 50.0)] and not region[pixel(-outer, 50.0)]  # outer walls
    assert not region[pixel(0.0, spec.open_end_y + 5.0)]  # below the open end


def test_single_trench_cell_region_is_its_interior():
    spec = TrenchGeometrySpec(width=20.0, trench_length=60.0, barrier_thickness=10.0)
    layout = GeometryLayout(spec)
    shape = _shape(layout)
    assert np.array_equal(spec.cell_region_mask(layout, shape, OFFSET), spec.interior_mask(layout, shape, OFFSET))


@pytest.mark.parametrize("mode", ["phase contrast", "fluorescence"])
def test_cell_over_the_septum_is_rendered_whole(mode):
    spec, layout = _dual()
    _, mask, expanded_scene, expanded_mask, no_cells = _render(spec, layout, 0.0, mode)
    assert expanded_mask.sum() == mask.sum()  # the label keeps its full outline
    if mode == "phase contrast":
        on_septum = (expanded_mask > 0) & (no_cells == MEDIA)  # cell pixels over PDMS
        assert on_septum.any()
        assert np.all(expanded_scene[on_septum] > MEDIA)  # the cell is drawn there, over the PDMS
        assert np.all(no_cells[on_septum] == MEDIA)  # and the device underneath is still PDMS


def test_cell_pushed_into_an_outer_wall_is_still_clipped():
    spec, layout = _dual()
    edge = spec.width + spec.septum_thickness / 2.0  # outer face of the right channel
    _, mask, _, expanded_mask, _ = _render(spec, layout, edge)
    assert 0 < expanded_mask.sum() < mask.sum()


@pytest.mark.parametrize("scale", [1.0, 0.5, 0.0])
def test_septum_opl_scale_sets_the_septum_between_fluid_and_pdms(scale):
    spec = DualTrenchGeometrySpec(width=20.0, trench_length=80.0, septum_thickness=10.0, septum_opl_scale=scale)
    layout = GeometryLayout(spec)
    *_, no_cells = _render(spec, layout, local_x=-15.0)
    # No cell sits on the septum, so the cell-free image shows it: one row half-way down, across the septum.
    row = no_cells[no_cells.shape[0] - 40]
    values = set(np.round(row, 6))
    expected = DEVICE + scale * (MEDIA - DEVICE)
    assert expected in values
    assert MEDIA in values and DEVICE in values  # the outer PDMS and the channels are unchanged


def test_septum_opl_scale_is_checked():
    with pytest.raises(ValueError, match="septum_opl_scale"):
        DualTrenchGeometrySpec(width=20.0, trench_length=80.0, septum_thickness=10.0, septum_opl_scale=1.5)
