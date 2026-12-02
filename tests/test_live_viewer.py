import numpy as np

from SyMBac.live_viewer import render_live_frame_image
from SyMBac.physics.microfluidic_geometry import GeometryLayout, TrenchGeometrySpec


def test_render_live_frame_image_draws_trench_and_cells():
    geometry = TrenchGeometrySpec(width=18.0, trench_length=39.0)
    layout = GeometryLayout(geometry)
    static_segments = geometry.preview_primitives(layout)
    frame_segments = [
        (
            np.array(
                [
                    layout.to_world_point((0.0, 12.0)),
                    layout.to_world_point((0.0, 20.0)),
                    layout.to_world_point((0.0, 28.0)),
                ],
                dtype=np.float64,
            ),
            np.array([3.0, 3.0, 3.0], dtype=np.float64),
        )
    ]

    image = render_live_frame_image(
        frame_segments,
        static_segments,
        layout.preview_shape,
    )
    left_wall = static_segments[-2]
    right_wall = static_segments[-1]
    wall_y = int(round((left_wall.p1[1] + left_wall.p2[1]) / 2.0))
    left_x = int(round(left_wall.p1[0]))
    right_x = int(round(right_wall.p1[0]))

    assert image.shape == layout.preview_shape
    assert image.dtype == np.uint8
    assert image.max() == 255
    assert np.count_nonzero(image == 255) > 0
    assert np.count_nonzero(image == 96) > 0
    assert image[wall_y, left_x] == 96
    assert image[wall_y, right_x] == 96


def test_species_values_are_distinct_stable_and_avoid_walls():
    from SyMBac.live_viewer import CELL_VALUE, WALL_VALUE, species_value

    assert species_value(None) == CELL_VALUE
    a, b = species_value("live-test-A"), species_value("live-test-B")
    assert a != b
    assert species_value("live-test-A") == a
    assert {a, b}.isdisjoint({0, WALL_VALUE, CELL_VALUE})


def test_cells_are_drawn_with_their_species_value():
    import pymunk

    from SyMBac.live_viewer import build_live_frame_segments, species_value
    from SyMBac.physics.config import CellConfig
    from SyMBac.physics.simcell import SimCell

    space = pymunk.Space()
    cells = [
        SimCell(space, config=CellConfig(SPECIES="live-test-A"), start_pos=(60.0, 60.0), group_id=1),
        SimCell(space, config=CellConfig(SPECIES="live-test-B"), start_pos=(60.0, 200.0), group_id=2),
        SimCell(space, config=CellConfig(), start_pos=(60.0, 340.0), group_id=3),
    ]
    frame_segments = build_live_frame_segments(cells)
    assert [entry[2] for entry in frame_segments] == [
        species_value("live-test-A"), species_value("live-test-B"), species_value(None)
    ]

    image = render_live_frame_image(frame_segments, [], (420, 400))
    for cell, (_, _, value) in zip(cells, frame_segments):
        x, y = cell.physics_representation.segments[0].position
        assert image[int(round(y)), int(round(x))] == value


def test_escape_key_resolves_for_new_and_old_qt_enum_styles():
    from types import SimpleNamespace

    from SyMBac.live_viewer import _escape_key

    scoped = SimpleNamespace(Qt=SimpleNamespace(Key=SimpleNamespace(Key_Escape="scoped")))  # PyQt6 / PySide6
    flat = SimpleNamespace(Qt=SimpleNamespace(Key_Escape="flat"))  # PyQt5
    assert _escape_key(scoped) == "scoped"
    assert _escape_key(flat) == "flat"

    import pytest

    QtCore = pytest.importorskip("pyqtgraph.Qt").QtCore  # whichever binding is installed
    key_enum = getattr(QtCore.Qt, "Key", None)
    expected = getattr(key_enum, "Key_Escape", None) or QtCore.Qt.Key_Escape
    assert _escape_key(QtCore) == expected
