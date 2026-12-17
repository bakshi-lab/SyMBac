"""The main channel drawn below the trench mouth (``render_synthetic(main_channel_um=...)``)."""
from types import SimpleNamespace

import numpy as np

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
