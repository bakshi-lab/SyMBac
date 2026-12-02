import numpy as np
import pymunk

from SyMBac.cell_snapshot import CellSnapshot
from SyMBac.physics.config import CellConfig
from SyMBac.physics.simcell import SimCell


def test_cell_snapshot_round_trip_from_real_simcell():
    space = pymunk.Space()
    cell = SimCell(space=space, config=CellConfig(), start_pos=(1, 2), group_id=3)

    snapshot = CellSnapshot(
        simcell=cell,
        t=5,
        mother_mask_label=1,
        generation=2,
        just_divided=True,
    )

    segment_dict = snapshot.to_segment_dict()

    assert segment_dict["mask_label"] == 3
    assert segment_dict["cell_id"] == 3
    assert segment_dict["positions"].shape[0] == len(cell.physics_representation.segments)
    assert segment_dict["radii"].shape[0] == len(cell.physics_representation.segments)
    assert isinstance(snapshot.position, pymunk.Vec2d)
    assert snapshot.t == 5
    assert snapshot.generation == 2
    assert snapshot.mother_mask_label == 1
    assert snapshot.just_divided is True
    assert np.all(segment_dict["radii"] > 0)


def test_snapshot_records_species_from_the_cells_config():
    space = pymunk.Space()
    labelled = SimCell(space=space, config=CellConfig(SPECIES="B"), start_pos=(0, 0), group_id=1)
    unlabelled = SimCell(space=space, config=CellConfig(), start_pos=(0, 50), group_id=2)

    assert CellSnapshot(simcell=labelled).species == "B"
    assert CellSnapshot(simcell=unlabelled).species is None


def test_snapshot_species_survives_pickling_and_old_pickles_load():
    import pickle

    space = pymunk.Space()
    cell = SimCell(space=space, config=CellConfig(SPECIES="A"), start_pos=(0, 0), group_id=1)
    snapshot = CellSnapshot(simcell=cell, t=4)

    restored = pickle.loads(pickle.dumps(snapshot))
    assert restored.species == "A"
    assert restored.t == 4

    del snapshot.species  # as saved by a version without species labels
    legacy = pickle.loads(pickle.dumps(snapshot))
    assert legacy.species is None
    assert legacy.t == 4


def test_lineage_table_includes_species():
    from SyMBac.lineage import Lineage

    space = pymunk.Space()
    cell = SimCell(space=space, config=CellConfig(SPECIES="B"), start_pos=(0, 0), group_id=1)

    assert Lineage._cell_to_record(CellSnapshot(simcell=cell))["species"] == "B"
