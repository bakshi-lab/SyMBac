"""Pressure-triggered, energy-barrier septum crossings (plan step 5a-2)."""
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

from SyMBac.physics.config import CellConfig, PhysicsConfig
from SyMBac.physics.dual_trench_geometry import (
    SEPTUM_CATEGORY,
    SEPTUM_COLLISION_TYPE,
    DualTrenchGeometrySpec,
)
from SyMBac.physics.dual_trench_species import seed_right_channel
from SyMBac.physics.microfluidic_geometry import GeometryLayout, segment_creator
from SyMBac.physics.septum_crossing import SeptumCrossing, classify_channel, wrong_channel_counts
from SyMBac.physics.simcell import SimCell
from SyMBac.physics.simulator import Simulator
from SyMBac.simulation import Simulation

PIX_MIC_CONV, RESIZE = 0.065, 1
SCALE = RESIZE / PIX_MIC_CONV
RADIUS = 0.5 * SCALE
STEPS_PER_FRAME = 20


def _geometry(septum_um=1.0):
    return DualTrenchGeometrySpec(width=1.45 * SCALE, trench_length=14.25 * SCALE, septum_thickness=septum_um * SCALE)


def _cell_config(layout, geometry, **overrides):
    start = layout.to_world_point(geometry.seed_cell_local_position(RADIUS))
    kwargs = dict(SEGMENT_RADIUS=RADIUS, GRANULARITY=4, SEED_CELL_SEGMENTS=12, GROWTH_RATE=0.0,
                  BASE_MAX_LENGTH=1e6, START_POS=start, START_ANGLE=np.pi / 2, SPECIES="A")
    kwargs.update(overrides)
    return CellConfig(**kwargs)


def _single_cell_sim(geometry, **crossing_kwargs):
    """One non-growing cell in the left channel, with the walls and the crossing hooks."""
    layout = GeometryLayout(geometry)
    crossing = SeptumCrossing(geometry, **{"permeability": 1.0, "seed": 0, **crossing_kwargs})
    sim = Simulator(
        PhysicsConfig(ITERATIONS=60, DAMPING=0.5),
        _cell_config(layout, geometry),
        post_init_hooks=[lambda s: geometry.build(s.space, layout), crossing._setup],
        post_step_hooks=[crossing._on_step],
        post_division_hooks=[crossing._on_division],
    )
    return sim, crossing, layout


def _run_frames(sim, crossing, n):
    for _ in range(n):
        for _ in range(STEPS_PER_FRAME):
            sim.step()
        crossing._on_frame(sim)


def _force_start(sim, crossing):
    """Make the cell press hard (as measured) so that permeability 1 starts an attempt."""
    _run_frames(sim, crossing, 1)  # learn the frame length
    crossing._press = {cell.group_id: 1e6 for cell in sim.cells}
    crossing._on_frame(sim)


def _add_obstacle(sim, layout, geometry, face_x):
    """Fill the right channel from local x = face_x outwards with a fixed wall."""
    half = (geometry.width + geometry.septum_thickness / 2.0 - face_x) / 2.0
    x = face_x + half
    top, bottom = layout.to_world_point((x, 0.0)), layout.to_world_point((x, geometry.open_end_y))
    body, shape = segment_creator(top, bottom, (0.0, 0.0), half)
    sim.space.add(body, shape)


def _kinds(crossing):
    return [event.kind for event in crossing.events]


@pytest.mark.parametrize(
    "kwargs",
    [
        {"permeability": -0.1},
        {"permeability": 1.5},
        {"permeability": 0.1, "push_strength": 0},
        {"permeability": 0.1, "crossing_frames": 0},
        {"permeability": 0.1, "give_up_frames": 0},
    ],
)
def test_parameters_are_validated(kwargs):
    with pytest.raises(ValueError):
        SeptumCrossing(_geometry(), **kwargs)


def test_extra_hooks_merge_with_other_hooks():
    crossing = SeptumCrossing(_geometry(), permeability=0.1)
    other = lambda sim: None  # noqa: E731
    hooks = crossing.extra_hooks(post_init=[other])
    assert hooks["post_init"] == [other, crossing._setup]
    assert hooks["post_step"] == [crossing._on_step]
    assert hooks["post_division"] == [crossing._on_division]
    assert hooks["post_frame"] == [crossing._on_frame]


def test_septum_is_tagged_and_projection_spares_crossing_bodies():
    geometry = _geometry()
    layout = GeometryLayout(geometry)
    space = pymunk.Space()
    geometry.build(space, layout)
    septa = [shape for shape in space.shapes if shape.collision_type == SEPTUM_COLLISION_TYPE]
    assert len(septa) == 1 and septa[0].filter.categories == SEPTUM_CATEGORY

    def body_at_middle(passing):
        body = pymunk.Body(1.0, 1.0)
        shape = pymunk.Circle(body, RADIUS)
        if passing:
            shape.filter = pymunk.ShapeFilter(mask=pymunk.ShapeFilter.ALL_MASKS() ^ SEPTUM_CATEGORY)
        body.position = layout.to_world_point((0.0, 200.0))
        return body

    normal, passing = body_at_middle(False), body_at_middle(True)
    assert geometry.project_body_inside_bounds(normal, RADIUS, layout)[1]  # pushed into a channel
    assert not geometry.project_body_inside_bounds(passing, RADIUS, layout)[1]  # left over the septum


def test_a_cell_that_does_not_press_never_tries():
    sim, crossing, _ = _single_cell_sim(_geometry())  # centred in its channel, away from the septum
    _run_frames(sim, crossing, 5)
    assert crossing.events == []


def test_unobstructed_attempt_commits_and_finishes_in_the_far_channel():
    geometry = _geometry()
    sim, crossing, layout = _single_cell_sim(geometry)
    _force_start(sim, crossing)
    _run_frames(sim, crossing, 10)

    assert _kinds(crossing) == ["start", "commit", "finish"]
    assert crossing.events[-1].to_channel == "right"
    assert crossing.crossing_cell_ids == set()
    cell = sim.cells[0]
    assert all(segment.shape.filter.mask & SEPTUM_CATEGORY for segment in cell.physics_representation.segments)
    snapshot = SimpleNamespace(segment_positions=[tuple(s.position) for s in cell.physics_representation.segments])
    assert classify_channel(snapshot, geometry, layout) == "right"


def test_attempt_that_cannot_pass_the_middle_gives_up_and_falls_back():
    geometry = _geometry()
    sim, crossing, layout = _single_cell_sim(geometry, give_up_frames=2)
    _add_obstacle(sim, layout, geometry, face_x=0.0)  # the far side starts at the septum's middle
    _force_start(sim, crossing)
    _run_frames(sim, crossing, 12)

    assert _kinds(crossing) == ["start", "give_up", "finish"]
    assert crossing.events[-1].to_channel == "left"


def _blocked_after_commit(give_up_frames):
    """A cell that can pass the septum's middle but not get into the far channel."""
    geometry = _geometry()
    sim, crossing, layout = _single_cell_sim(geometry, give_up_frames=give_up_frames)
    _add_obstacle(sim, layout, geometry, face_x=geometry.septum_thickness / 2.0 + 0.5 * RADIUS)
    _force_start(sim, crossing)
    return sim, crossing


def test_committed_attempt_falls_back_when_the_far_side_does_not_yield():
    sim, crossing = _blocked_after_commit(give_up_frames=4)
    _run_frames(sim, crossing, 20)

    assert _kinds(crossing) == ["start", "commit", "give_up", "finish"]
    assert crossing.events[-1].to_channel == "left"  # back home, not living in the septum
    commit, give_up = crossing.events[1], crossing.events[2]
    assert give_up.frame - commit.frame == 4
    assert crossing.crossing_cell_ids == set()


def test_without_give_up_a_committed_cell_stays_on_the_barrier():
    sim, crossing = _blocked_after_commit(give_up_frames=None)
    _run_frames(sim, crossing, 15)

    assert _kinds(crossing) == ["start", "commit"]
    assert crossing.crossing_cell_ids == {sim.cells[0].group_id}


def test_new_segments_get_the_passing_filter():
    sim, crossing, _ = _single_cell_sim(_geometry(), crossing_frames=1000)  # slow: still mid-attempt
    _force_start(sim, crossing)
    segment = sim.cells[0].physics_representation.segments[0]
    segment.shape.filter = pymunk.ShapeFilter(group=sim.cells[0].group_id)  # as a newly grown segment
    sim.step()
    assert not segment.shape.filter.mask & SEPTUM_CATEGORY


def test_after_division_each_part_goes_downhill():
    geometry = _geometry()
    layout = GeometryLayout(geometry)
    crossing = SeptumCrossing(geometry, permeability=1.0)
    space = pymunk.Space()

    def cell_at(local_x, group_id):
        config = _cell_config(layout, geometry, START_POS=layout.to_world_point((local_x, 100.0)))
        return SimCell(space, config=config, start_pos=config.START_POS, group_id=group_id)

    left_centre = geometry.channel_centres[0]
    mother, daughter = cell_at(left_centre, 1), cell_at(2.0, 2)  # mother home, daughter past the middle
    crossing._start(mother)
    crossing._on_division(mother, daughter)
    assert crossing.crossing_cell_ids == {2}
    assert crossing._attempts[2].phase == "drop"
    assert _kinds(crossing) == ["start", "stay", "inherit"]

    assert crossing._attempts[2].committed == crossing._attempts[2].started  # mother's clock, not a fresh one

    falling = SeptumCrossing(geometry, permeability=1.0)
    mother, daughter = cell_at(left_centre, 5), cell_at(2.0, 6)
    falling._start(mother)
    falling._attempts[5].phase = "fall"
    falling._on_division(mother, daughter)
    assert falling._attempts[6].phase == "fall"  # a falling cell's daughter does not turn back

    both_home = SeptumCrossing(geometry, permeability=1.0)
    mother, daughter = cell_at(left_centre, 3), cell_at(left_centre, 4)
    both_home._start(mother)
    both_home._on_division(mother, daughter)
    assert both_home.crossing_cell_ids == {3}  # divided before reaching the septum: the mother carries on


def _snapshot(local_xs, species, layout):
    return SimpleNamespace(species=species, segment_positions=[layout.to_world_point((x, 100.0)) for x in local_xs])


def test_classify_channel_and_wrong_channel_counts():
    geometry = _geometry()
    layout = GeometryLayout(geometry)
    left, right = geometry.channel_centres
    half = geometry.septum_thickness / 2.0
    assert classify_channel(_snapshot([left, left], "A", layout), geometry, layout) == "left"
    assert classify_channel(_snapshot([right], "A", layout), geometry, layout) == "right"
    assert classify_channel(_snapshot([-half - 1, 0.0], "A", layout), geometry, layout) == "crossing"
    assert classify_channel(_snapshot([left, right], "A", layout), geometry, layout) == "crossing"

    timeseries = [
        [_snapshot([left], "A", layout), _snapshot([right], "B", layout)],
        [_snapshot([left], "A", layout), _snapshot([0.0], "A", layout), _snapshot([left], "B", layout)],
    ]
    counts = wrong_channel_counts(timeseries, geometry, layout).set_index(["frame", "species"])
    assert counts.loc[(1, "A")].tolist() == [2, 1, 1, 0]  # total, home, crossing, other
    assert counts.loc[(1, "B")].tolist() == [1, 0, 0, 1]

    with pytest.raises(ValueError, match="home channel"):
        wrong_channel_counts([[_snapshot([0.0], "A", layout)]], geometry, layout)


def _two_species_run(tmp_path, permeability, frames):
    np.random.seed(0)
    geometry = _geometry()
    crossing = SeptumCrossing(geometry, permeability=permeability, seed=0)
    simulation = Simulation(
        trench_length=14.25, trench_width=1.45, cell_max_length=3.0, cell_width=1.0, max_length_std=0.3,
        width_std=0.05, lysis_p=0.0, sim_length=frames, pix_mic_conv=PIX_MIC_CONV, gravity=0, phys_iters=15,
        resize_amount=RESIZE, save_dir=str(tmp_path / "sim"), geometry=geometry,
        cell_config_overrides={"SPECIES": "A"},
        extra_hooks=crossing.extra_hooks(post_init=[seed_right_channel(geometry, species="B")]),
    )
    simulation.run_simulation(show_window=False)
    return simulation, crossing, wrong_channel_counts(simulation.cell_timeseries, geometry)


def test_zero_permeability_keeps_the_septum_sealed(tmp_path):
    _, crossing, counts = _two_species_run(tmp_path, permeability=0.0, frames=20)
    assert crossing.events == []
    assert counts.crossing.sum() == 0 and counts.in_other_channel.sum() == 0


def test_leaky_septum_records_cells_part_way_and_keeps_species(tmp_path):
    simulation, crossing, counts = _two_species_run(tmp_path, permeability=0.3, frames=30)
    assert "start" in _kinds(crossing)
    assert counts.crossing.sum() > 0  # attempts are recorded part-way across
    species_by_id = {}
    for frame in simulation.cell_timeseries:
        for snap in frame:
            assert species_by_id.setdefault(snap.ID, snap.species) == snap.species
