"""reshape_cell: rounder, wider or shorter cells, drawn from a segment chain."""
import numpy as np
import pytest

from SyMBac.drawing import draw_scene_from_segments, reshape_cell


def straight_cell(n=9, spacing=2.0, radius=5.0):
    positions = np.column_stack([np.arange(n) * spacing, np.zeros(n)])
    return positions, np.full(n, radius)


def outline(positions, radii):
    """End-to-end extent along x and the half-width profile, sampled densely."""
    x = np.linspace(positions[:, 0].min() - radii.max() - 1, positions[:, 0].max() + radii.max() + 1, 2001)
    half = np.max(np.sqrt(np.clip(radii[None] ** 2 - (x[:, None] - positions[None, :, 0]) ** 2, 0, None)), axis=1)
    inside = x[half > 0]
    return inside.min(), inside.max(), x, half


def test_roundness_zero_keeps_the_capsule():
    p, r = straight_cell()
    p2, r2 = reshape_cell(p, r, roundness=0.0)
    lo, hi, _, _ = outline(p, r)
    lo2, hi2, _, _ = outline(p2, r2)
    assert lo2 == pytest.approx(lo, abs=0.02) and hi2 == pytest.approx(hi, abs=0.02)
    assert np.allclose(r2, 5.0)


def test_roundness_one_traces_an_ellipse_of_the_same_length():
    p, r = straight_cell()
    p2, r2 = reshape_cell(p, r, roundness=1.0)
    lo, hi, x, half = outline(p2, r2)
    a, b, mid = (16 + 10) / 2, 5.0, 8.0
    assert lo == pytest.approx(mid - a, abs=0.05) and hi == pytest.approx(mid + a, abs=0.05)
    ellipse = b * np.sqrt(np.clip(1 - ((x - mid) / a) ** 2, 0, None))
    assert np.max(np.abs(half - ellipse)) < 0.06 * b  # spheres spaced b/4 apart: within 6% of the width


def test_width_and_length_scale():
    p, r = straight_cell()
    p2, r2 = reshape_cell(p, r, width_scale=1.4, length_scale=0.8)
    lo, hi, _, _ = outline(p2, r2)
    assert r2.max() == pytest.approx(7.0)
    assert hi - lo == pytest.approx(26 * 0.8, abs=0.05)


def test_shorter_than_wide_becomes_a_sphere():
    p, r = straight_cell()
    p2, r2 = reshape_cell(p, r, width_scale=2.0, length_scale=0.3)
    assert len(r2) == 1 and r2[0] == pytest.approx(10.0)
    assert p2[0] == pytest.approx([8.0, 0.0])


def test_septum_narrowing_is_kept():
    p, r = straight_cell()
    r = r.copy()
    r[4] = 2.0  # pinched in the middle
    p2, r2 = reshape_cell(p, r, roundness=0.5)
    middle = np.argmin(np.abs(p2[:, 0] - 8.0))
    assert r2[middle] < 0.6 * r2.max()


def test_bent_cell_keeps_its_bend():
    angle = np.linspace(0, np.pi / 4, 9)
    p = 40 * np.column_stack([np.sin(angle), 1 - np.cos(angle)])
    p2, _ = reshape_cell(p, np.full(9, 5.0), roundness=0.5)
    middle = p2[len(p2) // 2]
    assert np.linalg.norm(middle - 40 * np.array([np.sin(np.pi / 8), 1 - np.cos(np.pi / 8)])) < 0.5


def test_mask_follows_the_drawn_shape():
    p, r = straight_cell()
    seg = lambda pos, rad: [dict(positions=pos, radii=rad, mask_label=1, cell_id=1)]  # noqa: E731
    _, capsule = draw_scene_from_segments(seg(p, r), (40, 60), 15, True)
    _, ellipse = draw_scene_from_segments(seg(*reshape_cell(p, r, roundness=1.0)), (40, 60), 15, True)
    assert (ellipse > 0).sum() < (capsule > 0).sum()  # an ellipse covers less than its capsule
    assert (ellipse > 0).sum() > 0.85 * np.pi * 13 * 5  # but about the ellipse's area


@pytest.mark.parametrize("bad", [dict(roundness=1.5), dict(width_scale=0), dict(length_scale=-1)])
def test_rejects_bad_values(bad):
    p, r = straight_cell()
    with pytest.raises(ValueError):
        reshape_cell(p, r, **bad)
