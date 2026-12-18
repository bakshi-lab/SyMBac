"""Device drawing options of ``render_synthetic``: main channel below the mouth, outer channel, device blur."""
from types import SimpleNamespace

import numpy as np
import pytest

from SyMBac.renderer import Renderer


def _renderer(pix_mic_conv=0.1, resize_amount=3):
    renderer = Renderer.__new__(Renderer)  # only _add_main_channel is exercised: skip the full set-up
    renderer.simulation = SimpleNamespace(pix_mic_conv=pix_mic_conv, resize_amount=resize_amount)
    return renderer


def test_main_channel_is_fluid_then_pdms_below_the_scene():
    scene = np.full((30, 12), 5.0)
    out, cut_rows = _renderer()._add_main_channel(scene, height_um=2.0, fluid=29.0, pdms=75.0, kernel_size=10)

    channel = 20 * 3  # 2 µm / 0.1 µm per pixel, in resize_amount sub-pixels
    wall = 12  # ceil(10 / 3) * 3: at least the kernel, a whole number of output pixels
    assert out.shape == (30 + channel + wall, 12)
    np.testing.assert_array_equal(out[:30], scene)  # the scene itself is untouched
    assert (out[30:30 + channel] == 29.0).all()
    assert (out[30 + channel:] == 75.0).all()
    assert cut_rows * 3 == channel + wall  # cut after downscaling restores the original height


def test_cut_rows_restore_the_downscaled_height():
    scene = np.zeros((90, 9))
    out, cut_rows = _renderer(pix_mic_conv=0.065)._add_main_channel(scene, 40.0, 1.0, 2.0, kernel_size=301)
    assert out.shape[0] % 3 == 0
    assert out.shape[0] // 3 - cut_rows == scene.shape[0] // 3


def _device_scene():
    """PDMS (75) with a 3-pixel fluid slot (100) and one cell pixel (+5) in it."""
    no_cells = np.full((20, 41), 75.0)
    no_cells[:, 19:22] = 100.0
    scene = no_cells.copy()
    scene[10, 20] += 5.0
    return scene, no_cells


def test_outer_channel_widens_the_fluid_and_keeps_the_cells():
    scene, no_cells = _device_scene()
    out, out_no_cells = _renderer(pix_mic_conv=1.0, resize_amount=1)._reshape_device(
        scene, no_cells, pdms=75.0, fluid=100.0, outer_channel_um=4.0, device_blur_um=0.0)
    assert (out_no_cells[:, 15:26] == 100.0).all()  # slot plus 4 px each side
    assert (out_no_cells[:, :15] == 75.0).all() and (out_no_cells[:, 26:] == 75.0).all()
    np.testing.assert_array_equal(out - out_no_cells, scene - no_cells)


def test_device_blur_softens_the_device_not_the_cells():
    scene, no_cells = _device_scene()
    out, out_no_cells = _renderer(pix_mic_conv=1.0, resize_amount=1)._reshape_device(
        scene, no_cells, pdms=75.0, fluid=100.0, outer_channel_um=0.0, device_blur_um=1.0)
    assert 75.0 < out_no_cells[5, 18] < 100.0  # the wall edge is now in between
    np.testing.assert_allclose(out - out_no_cells, scene - no_cells)



@pytest.mark.parametrize("level, expected", [(0.0, 75.0), (0.4, 85.0), (1.0, 100.0)])
def test_outer_channel_level_sets_its_brightness_between_pdms_and_fluid(level, expected):
    scene, no_cells = _device_scene()
    out, out_no_cells = _renderer(pix_mic_conv=1.0, resize_amount=1)._reshape_device(
        scene, no_cells, pdms=75.0, fluid=100.0, outer_channel_um=4.0, device_blur_um=0.0,
        outer_channel_level=level)
    assert (out_no_cells[:, 15:19] == expected).all() and (out_no_cells[:, 22:26] == expected).all()  # wide channel
    assert (out_no_cells[:, 19:22] == 100.0).all()  # the slot itself stays fluid
    np.testing.assert_array_equal(out - out_no_cells, scene - no_cells)
