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

from SyMBac.physics.config import CellConfig, PhysicsConfig
from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.physics.microfluidic_geometry import GeometryLayout
from SyMBac.physics.simulator import Simulator
from SyMBac.simulation import Simulation

PIX_MIC_CONV, RESIZE = 0.065, 1
SCALE = RESIZE / PIX_MIC_CONV


def _geometry():
    return DualTrenchGeometrySpec(width=1.45 * SCALE, trench_length=14.25 * SCALE, septum_thickness=1.0 * SCALE)


def _simulator_with_seeds(geometry, first_species="A", **hook_kwargs):
    layout = GeometryLayout(geometry)
    radius = 0.5 * SCALE
    start = layout.to_world_point(geometry.seed_cell_local_position(radius))
    config = CellConfig(SEGMENT_RADIUS=radius, GRANULARITY=4, START_POS=start, START_ANGLE=np.pi / 2,
                        SPECIES=first_species)
    hook = seed_right_channel(geometry, species="B", **hook_kwargs)
    return Simulator(PhysicsConfig(), config, post_init_hooks=[hook]), layout


def test_hook_seeds_species_b_in_the_right_channel_with_its_overrides():
    geometry = _geometry()
    sim, layout = _simulator_with_seeds(geometry, config_overrides={"MAX_BEND_ANGLE": 0.05})

    seed_a, seed_b = sim.cells
    assert (seed_a.group_id, seed_a.config.SPECIES) == (1, "A")
    assert (seed_b.group_id, seed_b.config.SPECIES) == (2, "B")
    assert sim.next_group_id == 3
    assert seed_b.config.MAX_BEND_ANGLE == 0.05
    assert seed_a.config.MAX_BEND_ANGLE != 0.05
    for cell, channel in ((seed_a, "left"), (seed_b, "right")):
        for segment in cell.physics_representation.segments:
            assert geometry.channel_of(segment.position, layout) == channel


def test_hook_requires_a_distinct_label_on_the_first_seed():
    geometry = _geometry()
    with pytest.raises(ValueError, match="no species label"):
        _simulator_with_seeds(geometry, first_species=None)
    with pytest.raises(ValueError, match="Both channels"):
        _simulator_with_seeds(geometry, first_species="B")


def test_hook_rejects_overrides_it_sets_itself():
    with pytest.raises(ValueError, match="SPECIES"):
        seed_right_channel(_geometry(), species="B", config_overrides={"SPECIES": "C"})


def test_two_species_simulation_keeps_species_through_divisions(tmp_path):
    np.random.seed(0)
    geometry = _geometry()
    simulation = Simulation(
        trench_length=14.25,
        trench_width=1.45,
        cell_max_length=3.0,
        cell_width=1.0,
        max_length_std=0.0,
        width_std=0.0,
        lysis_p=0.0,
        sim_length=40,
        pix_mic_conv=PIX_MIC_CONV,
        gravity=0,
        phys_iters=15,
        resize_amount=RESIZE,
        save_dir=str(tmp_path / "sim"),
        geometry=geometry,
        cell_config_overrides={"SPECIES": "A"},
        extra_hooks={"post_init": [seed_right_channel(geometry, species="B")]},
    )
    simulation.run_simulation(show_window=False)
    _, layout = simulation.ensure_geometry_layout()
    snapshots = [snap for frame in simulation.cell_timeseries for snap in frame]

    first = {snap.ID: snap for snap in simulation.cell_timeseries[0]}
    assert first[1].species == "A" and geometry.channel_of(first[1].position, layout) == "left"
    assert first[2].species == "B" and geometry.channel_of(first[2].position, layout) == "right"

    species_by_id = {}
    for snap in snapshots:
        assert species_by_id.setdefault(snap.ID, snap.species) == snap.species  # never changes
    daughters = [snap for snap in snapshots if snap.mother_mask_label is not None]
    assert {species_by_id[snap.ID] for snap in daughters} == {"A", "B"}  # both species divided
    for snap in daughters:
        assert snap.species == species_by_id[snap.mother_mask_label]

    last_channels = {geometry.channel_of(snap.position, layout) for snap in simulation.cell_timeseries[-1]}
    assert last_channels == {"left", "right"}
