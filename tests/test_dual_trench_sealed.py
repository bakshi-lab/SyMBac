"""A sealed septum keeps the two species in their own channels (plan step 4)."""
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
from SyMBac.simulation import Simulation

PIX_MIC_CONV, RESIZE = 0.065, 1
SCALE = RESIZE / PIX_MIC_CONV
HOME_CHANNEL = {"A": "left", "B": "right"}


@pytest.mark.parametrize(
    "septum_um, brownian_mode",
    [
        (1.0, "teleport"),  # default jitter mode, standard septum
        (0.3, "velocity"),  # thin septum, dynamic jitter mode
    ],
)
def test_no_cell_centre_ever_enters_the_other_species_channel(tmp_path, septum_um, brownian_mode):
    np.random.seed(0)
    geometry = DualTrenchGeometrySpec(
        width=1.45 * SCALE, trench_length=14.25 * SCALE, septum_thickness=septum_um * SCALE
    )
    simulation = Simulation(
        trench_length=14.25,
        trench_width=1.45,
        cell_max_length=3.0,
        cell_width=1.0,
        max_length_std=0.3,
        width_std=0.05,
        lysis_p=0.0,
        sim_length=40,
        pix_mic_conv=PIX_MIC_CONV,
        gravity=0,
        phys_iters=15,
        resize_amount=RESIZE,
        save_dir=str(tmp_path / "sim"),
        geometry=geometry,
        brownian_longitudinal_std=0.1,
        brownian_transverse_std=0.1,
        brownian_rotation_std=0.02,
        brownian_application_mode=brownian_mode,
        cell_config_overrides={"SPECIES": "A"},
        extra_hooks={"post_init": [seed_right_channel(geometry, species="B")]},
    )
    simulation.run_simulation(show_window=False)
    _, layout = simulation.ensure_geometry_layout()

    leaks = [
        (t, snap.ID, snap.species)
        for t, frame in enumerate(simulation.cell_timeseries)
        for snap in frame
        if geometry.channel_of(snap.position, layout) != HOME_CHANNEL[snap.species]
    ]
    assert not leaks, f"(frame, cell ID, species) outside their home channel: {leaks[:10]}"

    # The check is only meaningful if both populations were present throughout.
    for frame in simulation.cell_timeseries:
        assert {snap.species for snap in frame} == {"A", "B"}
