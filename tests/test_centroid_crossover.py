"""Leaky cells and the centroid crossover check (plan step 6a)."""
import importlib.util
import sys
import types
from types import SimpleNamespace

import numpy as np
import pymunk
import pytest

if importlib.util.find_spec("napari") is None:
    napari_stub = types.ModuleType("napari")
    napari_stub.Viewer = object
    napari_stub.run = lambda: None
    sys.modules.setdefault("napari", napari_stub)

from SyMBac.physics.centroid_crossover import CentroidCrossover, centroid_channel
from SyMBac.physics.config import CellConfig, PhysicsConfig
from SyMBac.physics.dual_trench_geometry import SEPTUM_CATEGORY, DualTrenchGeometrySpec
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.physics.microfluidic_geometry import GeometryLayout
from SyMBac.physics.simcell import SimCell
from SyMBac.physics.simulator import Simulator
from SyMBac.simulation import Simulation

PIX_MIC_CONV, RESIZE = 0.065, 1
SCALE = RESIZE / PIX_MIC_CONV
RADIUS = 0.5 * SCALE
STEPS_PER_FRAME = 20


def _geometry():
    return DualTrenchGeometrySpec(width=1.45 * SCALE, trench_length=14.25 * SCALE, septum_thickness=1.0 * SCALE)


def _cell_config(layout, geometry, **overrides):
    start = layout.to_world_point(geometry.seed_cell_local_position(RADIUS))
    kwargs = dict(SEGMENT_RADIUS=RADIUS, GRANULARITY=4, SEED_CELL_SEGMENTS=12, GROWTH_RATE=0.0,
                  BASE_MAX_LENGTH=1e6, START_POS=start, START_ANGLE=np.pi / 2, SPECIES="A")
    kwargs.update(overrides)
    return CellConfig(**kwargs)


def _single_cell_sim(geometry, leak_fraction):
    """One non-growing cell in the left channel, with the walls and the crossover hooks."""
    layout = GeometryLayout(geometry)
    crossover = CentroidCrossover(geometry, leak_fraction=leak_fraction, seed=0)
    sim = Simulator(
        PhysicsConfig(ITERATIONS=60, DAMPING=0.5),
        _cell_config(layout, geometry),
        post_init_hooks=[lambda s: geometry.build(s.space, layout), crossover._setup],
        post_step_hooks=[crossover._on_step],
        post_division_hooks=[crossover._on_division],
    )
    crossover._on_frame(sim)  # first frame: the gate opens (nothing in the far channel)
    return sim, crossover, layout


def _add_cell(sim, layout, geometry, local_x, local_y):
    """Add a non-growing, upright cell centred at local (x, y)."""
    config = _cell_config(layout, geometry, START_POS=layout.to_world_point((local_x, local_y)), SPECIES="B")
    cell = SimCell(sim.space, config=config, start_pos=config.START_POS, group_id=sim.next_group_id)
    sim.colony.add_cell(cell)
    sim.next_group_id += 1
    return cell


def _run_frames(sim, crossover, n, push=0.0):
    """Run ``n`` frames; ``push`` sets every body's sideways speed (px/s) each step, standing in for neighbours."""
    for _ in range(n):
        for _ in range(STEPS_PER_FRAME):
            if push:
                for segment in sim.cells[0].physics_representation.segments:
                    segment.body.velocity = (push, 0.0)
            sim.step()
        crossover._on_frame(sim)


def _local_x(cell, layout):
    positions = np.array([tuple(s.position) for s in cell.physics_representation.segments])
    return layout.to_local_points(positions)[:, 0]


def _is_leaky(cell):
    return all(not s.shape.filter.mask & SEPTUM_CATEGORY for s in cell.physics_representation.segments)


@pytest.mark.parametrize("leak_fraction", [-0.1, 1.5])
def test_leak_fraction_is_validated(leak_fraction):
    with pytest.raises(ValueError):
        CentroidCrossover(_geometry(), leak_fraction=leak_fraction)


def test_extra_hooks_merge_with_other_hooks():
    crossover = CentroidCrossover(_geometry(), leak_fraction=0.1)
    other = lambda sim: None  # noqa: E731
    hooks = crossover.extra_hooks(post_init=[other])
    assert hooks["post_init"] == [other, crossover._setup]
    assert hooks["post_step"] == [crossover._on_step]
    assert hooks["post_division"] == [crossover._on_division]
    assert hooks["post_frame"] == [crossover._on_frame]


def test_a_solid_cell_is_stopped_by_the_septum():
    sim, crossover, layout = _single_cell_sim(_geometry(), leak_fraction=0.0)
    _run_frames(sim, crossover, 10, push=60.0)
    assert crossover.events == [] and not _is_leaky(sim.cells[0])
    assert np.all(_local_x(sim.cells[0], layout) < 0.0)


def test_a_leaky_cell_crosses_is_logged_once_and_settles_solid():
    geometry = _geometry()
    sim, crossover, layout = _single_cell_sim(geometry, leak_fraction=1.0)
    cell = sim.cells[0]
    assert _is_leaky(cell) and crossover.leaky_cell_ids == {cell.group_id}

    _run_frames(sim, crossover, 10, push=60.0)  # shoved across by "neighbours"
    _run_frames(sim, crossover, 10)  # then left alone

    assert [(e.from_channel, e.to_channel, e.species) for e in crossover.events] == [("left", "right", "A")]
    assert not _is_leaky(cell) and crossover.leaky_cell_ids == set()
    assert np.all(_local_x(cell, layout) > geometry.septum_thickness / 2.0)  # clear of the septum, in its new channel
    assert crossover.crossover_rate == pytest.approx(1 / 21)  # one crossover, one cell, 21 frames
    snapshot = SimpleNamespace(segment_positions=[tuple(s.position) for s in cell.physics_representation.segments])
    assert centroid_channel(snapshot, geometry, layout) == "right"


def test_a_straddling_cell_stays_leaky_until_it_is_on_one_side():
    sim, crossover, layout = _single_cell_sim(_geometry(), leak_fraction=1.0)
    cell = sim.cells[0]
    crossover._settling.add(cell.group_id)
    tilt = np.linspace(-2.0, 2.0, len(cell.physics_representation.segments))  # ends either side of the midline
    for segment, x in zip(cell.physics_representation.segments, tilt):
        segment.body.position = layout.to_world_point((x, layout.to_local_points([tuple(segment.position)])[0, 1]))
    crossover._on_frame(sim)
    assert _is_leaky(cell)


def test_a_wobble_across_the_midline_counts_once_and_going_back_does_not_count():
    sim, crossover, layout = _single_cell_sim(_geometry(), leak_fraction=1.0)
    cell = sim.cells[0]
    segments = cell.physics_representation.segments
    ys = [layout.to_local_points([tuple(s.position)])[0, 1] for s in segments]

    def place(xs):
        for segment, x, y in zip(segments, xs, ys):
            segment.body.position = layout.to_world_point((x, y))
        crossover._on_frame(sim)

    straddle = np.linspace(-1.0, 3.0, len(segments))  # centroid just right of the midline
    for xs in (straddle, -straddle, straddle):  # wobbles back and forth
        place(xs)
    assert crossover.events == [] and _is_leaky(cell)
    place(np.full(len(segments), 10.0))  # now wholly on the right
    assert [(e.from_channel, e.to_channel) for e in crossover.events] == [("left", "right")]
    assert not _is_leaky(cell)

    sim, crossover, layout = _single_cell_sim(_geometry(), leak_fraction=1.0)
    cell = sim.cells[0]
    segments = cell.physics_representation.segments
    place(straddle)  # starts settling
    place(np.full(len(segments), -10.0))  # but goes back home
    assert crossover.events == [] and _is_leaky(cell)  # still able, and the far side is still free


def test_the_gate_lets_cells_through_only_beside_free_space():
    geometry = _geometry()
    sim, crossover, layout = _single_cell_sim(geometry, leak_fraction=1.0)
    cell = sim.cells[0]
    assert _is_leaky(cell)
    y = layout.to_local_points([tuple(s.position) for s in cell.physics_representation.segments])[:, 1]

    right = geometry.channel_centres[1]
    far_away = _add_cell(sim, layout, geometry, right, y.max() + 200.0)  # in the far channel, but well below
    crossover._on_frame(sim)
    assert _is_leaky(cell)

    _add_cell(sim, layout, geometry, right, float(y.mean()))  # right beside it
    crossover._on_frame(sim)
    assert not _is_leaky(cell) and cell.group_id in crossover.able_cell_ids  # shut, but still able
    assert far_away.group_id not in crossover.able_cell_ids  # added by hand: never rolled


def test_a_cell_part_way_across_stays_let_through():
    geometry = _geometry()
    sim, crossover, layout = _single_cell_sim(geometry, leak_fraction=1.0)
    cell = sim.cells[0]
    segments = cell.physics_representation.segments
    ys = [layout.to_local_points([tuple(s.position)])[0, 1] for s in segments]
    for segment, x, y in zip(segments, np.linspace(-1.0, 3.0, len(segments)), ys):
        segment.body.position = layout.to_world_point((x, y))
    _add_cell(sim, layout, geometry, geometry.channel_centres[1], float(np.mean(ys)))
    crossover._on_frame(sim)
    assert _is_leaky(cell)


def test_new_segments_get_the_leaky_filter():
    sim, crossover, _ = _single_cell_sim(_geometry(), leak_fraction=1.0)
    segment = sim.cells[0].physics_representation.segments[0]
    segment.shape.filter = pymunk.ShapeFilter(group=sim.cells[0].group_id)  # as a newly grown segment
    sim.step()
    assert not segment.shape.filter.mask & SEPTUM_CATEGORY


def test_division_rolls_again_and_daughter_starts_on_its_mothers_side():
    geometry = _geometry()
    layout = GeometryLayout(geometry)
    space = pymunk.Space()

    def cell_at(local_x, group_id):
        config = _cell_config(layout, geometry, START_POS=layout.to_world_point((local_x, 100.0)))
        return SimCell(space, config=config, start_pos=config.START_POS, group_id=group_id)

    crossover = CentroidCrossover(geometry, leak_fraction=0.0)
    left = geometry.channel_centres[0]
    mother, daughter = cell_at(left, 1), cell_at(left, 2)
    crossover._side[1] = "left"
    crossover._set_leaky(mother, True)
    crossover._on_division(mother, daughter)
    assert crossover.leaky_cell_ids == set()  # both parts rolled solid (leak 0), and both sit on one side
    assert not _is_leaky(mother) and not _is_leaky(daughter)
    assert crossover._side[2] == "left"

    straddling = cell_at(0.0, 3)
    segments = straddling.physics_representation.segments
    for segment, x in zip(segments, np.linspace(-2.0, 2.0, len(segments))):  # ends either side of the midline
        segment.body.position = layout.to_world_point((x, 100.0))
    mother = cell_at(left, 4)
    crossover._side[4] = "left"
    crossover._set_leaky(mother, True)
    crossover._on_division(mother, straddling)
    assert _is_leaky(straddling) and 3 in crossover._settling  # stays leaky until it is on one side


def test_centroid_channel():
    geometry = _geometry()
    layout = GeometryLayout(geometry)
    snap = lambda xs: SimpleNamespace(segment_positions=[layout.to_world_point((x, 100.0)) for x in xs])  # noqa: E731
    assert centroid_channel(snap([-20, -10, 5]), geometry, layout) == "left"
    assert centroid_channel(snap([-5, 10, 20]), geometry, layout) == "right"


def _two_species_run(tmp_path, leak_fraction, frames):
    np.random.seed(0)
    geometry = _geometry()
    crossover = CentroidCrossover(geometry, leak_fraction=leak_fraction, seed=0)
    simulation = Simulation(
        trench_length=14.25, trench_width=1.45, cell_max_length=6.65, cell_width=1.0, max_length_std=0.3,
        width_std=0.05, lysis_p=0.0, sim_length=frames, pix_mic_conv=PIX_MIC_CONV, gravity=0, phys_iters=15,
        resize_amount=RESIZE, save_dir=str(tmp_path / "sim"), geometry=geometry,
        cell_config_overrides={"SPECIES": "A"},
        extra_hooks=crossover.extra_hooks(post_init=[seed_right_channel(geometry, species="B")]),
    )
    simulation.run_simulation(show_window=False)
    return simulation, crossover, geometry


def test_zero_leak_fraction_keeps_the_septum_sealed(tmp_path):
    simulation, crossover, geometry = _two_species_run(tmp_path, leak_fraction=0.0, frames=40)
    home = {"A": "left", "B": "right"}
    assert crossover.events == [] and crossover.cell_frames > 0
    for frame in simulation.cell_timeseries:
        for snap in frame:
            assert centroid_channel(snap, geometry) == home[snap.species]
