import importlib.util
import sys
import types

import pymunk
import pytest

if importlib.util.find_spec("napari") is None:
    napari_stub = types.ModuleType("napari")
    napari_stub.Viewer = object
    napari_stub.run = lambda: None
    sys.modules.setdefault("napari", napari_stub)

from SyMBac.simulation import Simulation


def _simulation_kwargs(tmp_path):
    return {
        "trench_length": 15,
        "trench_width": 1.5,
        "cell_max_length": 6.0,
        "max_length_std": 0.0,
        "cell_width": 1.0,
        "width_std": 0.0,
        "lysis_p": 0.0,
        "sim_length": 1,
        "pix_mic_conv": 0.065,
        "gravity": 0,
        "phys_iters": 1,
        "resize_amount": 1,
        "substeps": 2,
        "save_dir": str(tmp_path / "sim"),
    }


@pytest.mark.parametrize(
    "bad, error",
    [
        ({"after_everything": []}, ValueError),
        ([lambda sim: None], TypeError),
        ({"post_step": [42]}, TypeError),
        ({"post_frame": [lambda: None]}, ValueError),  # must take the Simulator
    ],
)
def test_extra_hooks_are_validated(tmp_path, bad, error):
    with pytest.raises(error):
        Simulation(**_simulation_kwargs(tmp_path), extra_hooks=bad)


def test_extra_hooks_default_to_none_for_every_event(tmp_path):
    simulation = Simulation(**_simulation_kwargs(tmp_path))
    assert set(simulation.extra_hooks) == set(Simulation._HOOK_EVENTS)
    assert all(hooks == [] for hooks in simulation.extra_hooks.values())


def test_extra_hooks_run_after_the_built_in_hooks(tmp_path):
    calls = {"post_init": 0, "post_step": 0, "static_shapes_at_init": 0}

    def on_init(sim):
        calls["post_init"] += 1
        calls["static_shapes_at_init"] = sum(
            shape.body.body_type == pymunk.Body.STATIC for shape in sim.space.shapes
        )

    def on_step(sim):
        calls["post_step"] += 1

    simulation = Simulation(
        **_simulation_kwargs(tmp_path),
        extra_hooks={"post_init": [on_init], "post_step": [on_step]},
    )
    simulation.run_simulation(show_window=False)

    assert calls["post_init"] == 1
    assert calls["static_shapes_at_init"] > 0  # walls were built before the extra hook ran
    assert calls["post_step"] == (simulation.sim_length + 2) * simulation.substeps


def test_post_frame_hooks_run_once_per_frame_after_substeps(tmp_path):
    step_counts = []
    kwargs = _simulation_kwargs(tmp_path) | {"sim_length": 3}
    simulation = Simulation(**kwargs, extra_hooks={"post_frame": [lambda sim: step_counts.append(sim.frame_count)]})
    simulation.run_simulation(show_window=False)

    n_frames = simulation.sim_length + 2  # two warm-up frames are run but not recorded
    assert step_counts == [simulation.substeps * (i + 1) for i in range(n_frames)]


def test_post_frame_changes_are_in_that_frames_recorded_cells(tmp_path):
    shifted = []

    def nudge_cells(sim):
        for cell in sim.cells:
            for segment in cell.physics_representation.segments:
                segment.body.position += (0.25, 0.0)
        shifted.append({cell.group_id: [tuple(s.position) for s in cell.physics_representation.segments]
                        for cell in sim.cells})

    kwargs = _simulation_kwargs(tmp_path) | {"sim_length": 2}
    simulation = Simulation(**kwargs, extra_hooks={"post_frame": [nudge_cells]})
    simulation.run_simulation(show_window=False)

    for t, frame in enumerate(simulation.cell_timeseries):
        after_hook = shifted[t + 2]  # recorded frame t is run frame t + 2
        for snap in frame:
            assert [tuple(p) for p in snap.segment_positions] == after_hook[snap.ID]
