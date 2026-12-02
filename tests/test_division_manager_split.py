import pytest
import pymunk

from SyMBac.physics.config import CellConfig
from SyMBac.physics.division_manager import DivisionManager
from SyMBac.physics.simcell import SimCell


def test_split_cell_resets_both_growth_accumulators_and_birth_lengths():
    space = pymunk.Space()
    config = CellConfig(SEED_CELL_SEGMENTS=12, MIN_LENGTH_AFTER_DIVISION=3)
    manager = DivisionManager(space=space, config=config)
    mother = SimCell(space=space, config=config, start_pos=(0, 0), group_id=1)

    mother.num_segments_at_division_start = mother.physics_representation.num_segments
    mother.division_bias = 0
    mother.physics_representation.growth_accumulator_head = 2.5
    mother.physics_representation.growth_accumulator_tail = 3.5

    daughter = manager.split_cell(mother, next_group_id=2)

    assert mother.physics_representation.growth_accumulator_head == pytest.approx(0.0)
    assert mother.physics_representation.growth_accumulator_tail == pytest.approx(0.0)
    assert daughter.physics_representation.growth_accumulator_head == pytest.approx(0.0)
    assert daughter.physics_representation.growth_accumulator_tail == pytest.approx(0.0)

    assert mother.birth_length == pytest.approx(mother.length)
    assert daughter.birth_length == pytest.approx(daughter.length)


def _species_configs():
    """A simulation-wide config and a different per-cell (species B) config."""
    global_config = CellConfig(SEED_CELL_SEGMENTS=12, MIN_LENGTH_AFTER_DIVISION=3, SPECIES="A")
    species_b = CellConfig(
        SEED_CELL_SEGMENTS=12,
        MIN_LENGTH_AFTER_DIVISION=5,
        SEPTUM_DURATION=3.0,
        MAX_BEND_ANGLE=0.05,
        SPECIES="B",
    )
    return global_config, species_b


def test_daughter_inherits_mothers_config_not_the_managers():
    space = pymunk.Space()
    global_config, species_b = _species_configs()
    manager = DivisionManager(space=space, config=global_config)
    mother = SimCell(space=space, config=species_b, start_pos=(0, 0), group_id=1)
    mother.num_segments_at_division_start = mother.physics_representation.num_segments
    mother.division_bias = 0

    daughter = manager.split_cell(mother, next_group_id=2)

    assert daughter.config is species_b
    assert daughter.config.SPECIES == "B"
    assert mother.config is species_b


def test_division_timing_and_limits_use_the_cells_own_config():
    space = pymunk.Space()
    global_config, species_b = _species_configs()
    manager = DivisionManager(space=space, config=global_config)
    cell = SimCell(space=space, config=species_b, start_pos=(0, 0), group_id=1)

    manager.update_septum_progress(cell, dt=0.3)
    assert cell.septum_progress == pytest.approx(0.3 / species_b.SEPTUM_DURATION)

    # 8 segments split 4 / 4: allowed by the global minimum (3), not by B's (5).
    cell.physics_representation.segments = cell.physics_representation.segments[:8]
    cell.max_length = 0.0
    assert not manager.ready_to_divide(cell)
