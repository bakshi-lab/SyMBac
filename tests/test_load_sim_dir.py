"""A saved simulation can be loaded again with ``load_sim_dir``."""
import pickle

import pymunk
import pytest

from SyMBac.physics.config import CellConfig
from SyMBac.physics.joints import CellDampedRotarySpring, CellJoint, CellRotaryLimitJoint
from SyMBac.simulation import Simulation


class _Segment:
    def __init__(self, x):
        self.body = pymunk.Body(1, 1)
        self.body.position = (x, 0)


def _config():
    return CellConfig(
        SEGMENT_RADIUS=10,
        GRANULARITY=4,
        PIVOT_JOINT_STIFFNESS=1e5,
        ROTARY_LIMIT_JOINT=True,
        MAX_BEND_ANGLE=0.01,
        STIFFNESS=3e5,
        DAMPED_ROTARY_SPRING=True,
        ROTARY_SPRING_STIFFNESS=2e5,
        ROTARY_SPRING_DAMPING=1e3,
    )


@pytest.mark.parametrize("joint_class", [CellJoint, CellRotaryLimitJoint, CellDampedRotarySpring])
def test_cell_joints_survive_pickling(joint_class):
    a, b = _Segment(0), _Segment(5)
    space = pymunk.Space()
    joint = joint_class(a, b, _config())
    space.add(a.body, b.body, joint)

    restored = pickle.loads(pickle.dumps(space))

    (restored_joint,) = restored.constraints
    assert type(restored_joint) is joint_class
    assert restored_joint.max_force == joint.max_force
    assert set(restored_joint.__dict__) >= {k for k in joint.__dict__ if not k.startswith("_")}
    assert {restored_joint.a, restored_joint.b} == set(restored.bodies)


def _kwargs(save_dir):
    return dict(trench_length=15, trench_width=1.5, cell_max_length=6.0, max_length_std=0.2, cell_width=1.0,
                width_std=0.1, lysis_p=0.0, sim_length=5, pix_mic_conv=0.065, gravity=0, phys_iters=2,
                resize_amount=1, save_dir=str(save_dir), substeps=1)


def test_saved_simulation_loads_with_load_sim_dir(tmp_path):
    original = Simulation(**_kwargs(tmp_path / "run"))
    original.run_simulation(show_window=False)

    loaded = Simulation(**_kwargs(tmp_path / "reload"), load_sim_dir=str(tmp_path / "run"))

    assert len(loaded.cell_timeseries) == len(original.cell_timeseries)
    assert len(loaded.space.constraints) == len(original.space.constraints) > 0
    assert len(loaded.space.bodies) == len(original.space.bodies)
