import numpy as np
import pytest
from scipy import ndimage

from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.microfluidic_geometry import GeometryLayout

OFFSET = 30.0
W, L, T = 20.0, 60.0, 10.0


def _spec(septum=10.0):
    spec = DualTrenchGeometrySpec(width=W, trench_length=L, septum_thickness=septum, barrier_thickness=T)
    return spec, GeometryLayout(spec, min_preview_size=0)


def _inside(spec, layout, local_xy, radius=1.0):
    world = layout.to_world_points([local_xy])
    return spec.positions_within_bounds(world, [radius], layout, enforce_open_end_cap=False)


@pytest.mark.parametrize(
    "point, expected",
    [
        ((-15.0, 40.0), True),   # centre of left channel
        ((15.0, 40.0), True),    # centre of right channel
        ((22.0, 40.0), True),    # right channel, near the outer wall
        ((0.0, 40.0), False),    # middle of the septum
        ((-4.5, 40.0), False),   # inside septum face (septum spans -5..5)
        ((-5.5, 40.0), False),   # channel fluid, but a radius-1 ball would overlap the septum
        ((-26.0, 40.0), False),  # inside left outer wall
        ((-15.0, -5.0), False),  # above the closed end
    ],
)
def test_points_inside_and_outside(point, expected):
    spec, layout = _spec()
    assert _inside(spec, layout, point) is expected


def test_cell_past_open_end_is_out_of_bounds():
    spec, layout = _spec()
    past = layout.to_world_points([(-15.0, spec.open_end_y + 10.0)] * 3)
    inside = layout.to_world_points([(-15.0, 40.0)] * 3)
    assert spec.cell_out_of_bounds(past, [1.0] * 3, layout)
    assert not spec.cell_out_of_bounds(inside, [1.0] * 3, layout)


def test_seed_is_in_left_channel():
    spec, layout = _spec()
    x, y = spec.seed_cell_local_position(segment_radius=3.0)
    assert x == pytest.approx(spec.channel_centres[0]) and x < 0
    assert _inside(spec, layout, (x, y), radius=3.0)


def _mask(spec, layout):
    shape = (int(layout.world_bounds.max_y + 2 * OFFSET), int(layout.world_bounds.max_x + 2 * OFFSET))
    return spec.interior_mask(layout, shape, OFFSET), shape


def _col(layout, local_x):
    return int(round(local_x + OFFSET + layout.world_offset[0]))


def test_interior_mask_has_two_separate_channels_and_empty_septum():
    spec, layout = _spec()
    mask, shape = _mask(spec, layout)
    assert mask.shape == shape
    assert not mask[:, _col(layout, 0.0)].any()
    assert mask[:, _col(layout, -15.0)].any() and mask[:, _col(layout, 15.0)].any()
    _, n_regions = ndimage.label(mask)
    assert n_regions == 2


@pytest.mark.parametrize("septum", [2.0, 10.0, 40.0])  # thin septum limits the cap; thick one does not
def test_walls_never_intrude_into_interior(septum):
    """The physical walls and the interior mask describe the same shape."""
    spec, layout = _spec(septum)
    mask, _ = _mask(spec, layout)
    rows, cols = np.nonzero(mask)
    points = np.column_stack([cols - OFFSET, rows - OFFSET])  # world coordinates
    for seg in spec.preview_primitives(layout):
        a, b = np.asarray(seg.p1), np.asarray(seg.p2)
        ab = b - a
        t = np.clip(((points - a) @ ab) / max(ab @ ab, 1e-12), 0.0, 1.0)
        dist = np.linalg.norm(points - (a + t[:, None] * ab), axis=1)
        assert dist.min() >= seg.thickness - 1e-6


def test_characteristic_width_is_one_channel():
    spec, _ = _spec()
    assert spec.characteristic_width == W


def test_septum_thickness_must_be_positive():
    with pytest.raises(ValueError):
        DualTrenchGeometrySpec(width=W, trench_length=L, septum_thickness=0.0)


def test_seed_positions_mirror_across_the_septum():
    spec, layout = _spec()
    left = spec.seed_cell_local_position(3.0, channel="left")
    right = spec.seed_cell_local_position(3.0, channel="right")
    assert right == pytest.approx((-left[0], left[1]))
    assert spec.channel_of(layout.to_world_point(left), layout) == "left"
    assert spec.channel_of(layout.to_world_point(right), layout) == "right"
    with pytest.raises(ValueError):
        spec.seed_cell_local_position(3.0, channel="middle")
