import importlib.util
import sys
import types

import numpy as np
import pytest

if importlib.util.find_spec("napari") is None:
    napari_stub = types.ModuleType("napari")
    napari_stub.Viewer = object
    napari_stub.run = lambda: None
    sys.modules.setdefault("napari", napari_stub)

from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.physics.species import Species
from SyMBac.simulation import Simulation

PIX_MIC_CONV = 0.065


def _simulation(tmp_path, **kwargs):
    base = dict(
        trench_length=14.25, trench_width=1.45, cell_max_length=6.65, cell_width=1.1, max_length_std=0.3,
        width_std=0.05, lysis_p=0.0, sim_length=1, pix_mic_conv=PIX_MIC_CONV, gravity=0, phys_iters=1,
        resize_amount=3, substeps=1, save_dir=str(tmp_path / "sim"),
    )
    base.update(kwargs)
    return Simulation(**base)


def test_species_matches_simulations_own_conversion(tmp_path):
    simulation = _simulation(tmp_path)
    simulation.run_simulation(show_window=False)
    resolved = simulation._resolved_cell_config

    same = Species("A", cell_width=1.1, cell_max_length=6.65, max_length_std=0.3, width_std=0.05,
                   max_bend_angle=resolved.MAX_BEND_ANGLE)
    for field, value in same.config_overrides(PIX_MIC_CONV, 3).items():
        if field != "SPECIES":
            assert getattr(resolved, field) == pytest.approx(value), field


def test_species_scales_with_its_own_size_and_settings():
    small = Species("s", cell_width=0.5, cell_max_length=2.0).config_overrides(PIX_MIC_CONV, 3)
    large = Species("l", cell_width=1.0, cell_max_length=4.0, growth_speed=2.0, bend_stiffness=0.5,
                    max_bend_angle=0.05).config_overrides(PIX_MIC_CONV, 3)
    assert large["SEGMENT_RADIUS"] == pytest.approx(2 * small["SEGMENT_RADIUS"])
    assert large["BASE_MAX_LENGTH"] == pytest.approx(2 * small["BASE_MAX_LENGTH"])
    assert large["GROWTH_RATE"] == pytest.approx(2 * 2 * small["GROWTH_RATE"])  # twice the width, twice the speed
    assert large["STIFFNESS"] == pytest.approx(0.5 * 2 * small["STIFFNESS"])
    assert large["MAX_BEND_ANGLE"] == 0.05 and "MAX_BEND_ANGLE" not in small
    assert "MAX_LENGTH_STD" not in small and "WIDTH_STD" not in small  # None keeps the simulation's


@pytest.mark.parametrize(
    "kwargs",
    [
        {"name": ""},
        {"cell_width": 0},
        {"cell_max_length": -1},
        {"width_std": -0.1},
        {"growth_speed": 0},
        {"bend_stiffness": 0},
        {"max_bend_angle": 0},
    ],
)
def test_species_validation(kwargs):
    with pytest.raises(ValueError):
        Species(**{"name": "A", "cell_width": 1.0, "cell_max_length": 3.0, **kwargs})


def test_two_species_in_microns_keep_their_own_size(tmp_path):
    np.random.seed(0)
    scale = 1 / PIX_MIC_CONV
    geometry = DualTrenchGeometrySpec(width=1.45 * scale, trench_length=14.25 * scale, septum_thickness=1.0 * scale)
    wide = Species("wide", cell_width=1.0, cell_max_length=3.0, width_std=0.0)
    thin = Species("thin", cell_width=0.7, cell_max_length=4.0, width_std=0.0, max_bend_angle=0.05)
    simulation = _simulation(
        tmp_path, cell_width=1.0, cell_max_length=3.0, max_length_std=0.0, width_std=0.0, resize_amount=1,
        sim_length=25, substeps=100, phys_iters=15, geometry=geometry,
        cell_config_overrides=wide.config_overrides(PIX_MIC_CONV, 1),
        extra_hooks={"post_init": [seed_right_channel(
            geometry, species=thin.name, config_overrides=thin.config_overrides(PIX_MIC_CONV, 1))]},
    )
    simulation.run_simulation(show_window=False)

    widths = {"wide": [], "thin": []}
    for frame in simulation.cell_timeseries:
        for snap in frame:
            widths[snap.species].append(snap.width)
    assert np.median(widths["wide"]) == pytest.approx(1.0 * scale, rel=0.05)
    assert np.median(widths["thin"]) == pytest.approx(0.7 * scale, rel=0.05)
    assert len(set(snap.ID for frame in simulation.cell_timeseries for snap in frame if snap.species == "thin")) > 1
