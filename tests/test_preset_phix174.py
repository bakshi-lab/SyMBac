"""The phiX174 / E. coli C preset's infection shape schedule."""
from types import SimpleNamespace

from SyMBac.presets import phix174_ecoli_c as P


def test_healthy_cells_only_get_rounded_ends():
    shape = P.cell_shape(infected_fraction=0.0)
    assert shape(SimpleNamespace(ID=3, t=200)) == dict(roundness=P.HEALTHY_ROUNDNESS)


def test_infected_cells_round_up_gradually_then_stay():
    shape = P.cell_shape(infected_fraction=1.0)
    cell = 7
    start = P.infection_frame(cell, 1.0)
    before = shape(SimpleNamespace(ID=cell, t=start - 1))
    half = shape(SimpleNamespace(ID=cell, t=start + P.ROUNDING_FRAMES / 2))
    done = shape(SimpleNamespace(ID=cell, t=start + 5 * P.ROUNDING_FRAMES))
    assert before == dict(roundness=P.HEALTHY_ROUNDNESS)
    assert 1 < half["width_scale"] < P.INFECTED_SHAPE["width_scale"]
    assert done["width_scale"] == P.INFECTED_SHAPE["width_scale"]
    assert done["length_scale"] == P.INFECTED_SHAPE["length_scale"]


def test_infected_fraction_and_fixed_fate():
    infected = [P.infection_frame(i, 0.3) is not None for i in range(2000)]
    assert 0.25 < sum(infected) / 2000 < 0.35
    assert P.infection_frame(11, 0.3) == P.infection_frame(11, 0.3)
    lo, hi = P.INFECTION_FRAMES
    assert all(lo <= P.infection_frame(i, 1.0) <= hi for i in range(100))


def test_simulation_kwargs_carry_the_stiff_joints():
    kw = P.simulation_kwargs()
    assert kw["trench_width"] == P.TRENCH_WIDTH_UM
    assert kw["cell_config_overrides"]["PIVOT_JOINT_STIFFNESS"] > 5_000
