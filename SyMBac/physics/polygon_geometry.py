"""A microfluidic device of any outline, given as a list of points.

The outline is the inside face of the device walls, drawn as an open polyline: it starts
at one end of the opening, runs round the walls, and ends at the other end of the
opening. The opening (the open end, where cells leave) is the straight edge joining the
last point back to the first. It must be horizontal and lie below every other point.

Coordinates are simulation pixels with y pointing down, as in the other geometry specs:
the closed end is at the top of the image and the open end at the bottom.
"""
from __future__ import annotations

import numpy as np
import pymunk

from SyMBac.physics.microfluidic_geometry import (
    Bounds2D,
    GeometryLayout,
    GeometrySpec,
    SegmentPrimitive,
    _add_world_segment,
)


def points_in_polygon(points, polygon) -> np.ndarray:
    """Even-odd test of which points lie inside a closed polygon.

    Parameters
    ----------
    points : array_like, shape (P, 2)
        Points to test, as (x, y).
    polygon : array_like, shape (N, 2)
        Polygon corners in order; the last corner joins back to the first.

    Returns
    -------
    numpy.ndarray of bool, shape (P,)
    """
    points = np.asarray(points, dtype=np.float64).reshape(-1, 2)
    polygon = np.asarray(polygon, dtype=np.float64)
    x, y = points[:, 0], points[:, 1]
    inside = np.zeros(len(points), dtype=bool)
    for (x1, y1), (x2, y2) in zip(polygon, np.roll(polygon, -1, axis=0)):
        crosses = (y1 > y) != (y2 > y)
        with np.errstate(divide="ignore", invalid="ignore"):
            x_cross = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
        inside ^= crosses & (x < x_cross)
    return inside


def nearest_on_segments(points, starts, ends) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Nearest point on any of several line segments, for each point.

    Parameters
    ----------
    points : array_like, shape (P, 2)
    starts, ends : array_like, shape (S, 2)
        Segment end points.

    Returns
    -------
    distance : numpy.ndarray, shape (P,)
    nearest : numpy.ndarray, shape (P, 2)
        The closest point on the segments.
    index : numpy.ndarray of int, shape (P,)
        Which segment it lies on.
    """
    points = np.asarray(points, dtype=np.float64).reshape(-1, 2)
    best = np.full(len(points), np.inf)
    nearest = np.zeros_like(points)
    index = np.zeros(len(points), dtype=int)
    for i, (a, b) in enumerate(zip(np.asarray(starts, float), np.asarray(ends, float))):
        ab = b - a
        t = np.clip(((points - a) @ ab) / max(float(ab @ ab), 1e-12), 0.0, 1.0)
        foot = a + t[:, None] * ab
        distance = np.hypot(*(points - foot).T)
        closer = distance < best
        best[closer], nearest[closer], index[closer] = distance[closer], foot[closer], i
    return best, nearest, index


def _segments_cross(p1, p2, q1, q2) -> bool:
    """Whether two segments properly intersect (touching at an end does not count)."""
    def side(a, b, c):
        return np.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
    return side(p1, p2, q1) * side(p1, p2, q2) < 0 and side(q1, q2, p1) * side(q1, q2, p2) < 0


class PolygonGeometrySpec(GeometrySpec):
    """A device whose walls follow any outline (family machine, crypt, hand-drawn shape).

    Parameters
    ----------
    wall : array_like, shape (N, 2)
        Inside face of the walls as (x, y) points in simulation pixels, y down. It starts
        and ends at the two ends of the opening, which must share the same y and lie below
        every other point. At least 3 points; the outline must not cross itself.
    wall_thickness : float
        Thickness of the walls in pixels (drawn outside the outline).
    seed_position : tuple of float, optional
        Where the first cell starts, in the same coordinates as ``wall``. By default it is
        the highest point (closest to the closed end) with room for a cell.
    exit_fraction : float
        See :class:`~SyMBac.physics.microfluidic_geometry.GeometrySpec`.
    """

    def __init__(self, wall, wall_thickness: float = 10.0, seed_position=None, exit_fraction: float = 1.0):
        super().__init__(exit_fraction=exit_fraction)
        wall = np.asarray(wall, dtype=np.float64)
        if wall.ndim != 2 or wall.shape[1] != 2 or len(wall) < 3:
            raise ValueError("wall must be an (N, 2) array of at least 3 points.")
        extent = float(np.ptp(wall, axis=0).max())
        if extent <= 0:
            raise ValueError("wall points must not all coincide.")
        mouth_y = wall[[0, -1], 1]
        if not np.isclose(mouth_y[0], mouth_y[1], atol=1e-6 * extent):
            raise ValueError("The first and last wall points are the ends of the opening, so they must share one y.")
        if np.any(wall[1:-1, 1] >= mouth_y.mean()):
            raise ValueError("The opening must be the lowest edge: every other wall point needs a smaller y.")
        if np.isclose(wall[0, 0], wall[-1, 0]):
            raise ValueError("The opening has zero width.")
        closed = np.vstack([wall, wall[:1]])
        edges = list(zip(closed[:-1], closed[1:]))
        for i in range(len(edges)):
            for j in range(i + 2, len(edges)):
                if i == 0 and j == len(edges) - 1:
                    continue  # neighbours across the closing corner
                if _segments_cross(*edges[i], *edges[j]):
                    raise ValueError(f"The outline crosses itself (edges {i} and {j}).")

        # Local frame: closed end at y = 0, opening centred on x = 0.
        shift = np.array([-0.5 * (wall[0, 0] + wall[-1, 0]), -wall[:, 1].min()])
        self._shift = shift
        self.wall = wall + shift
        self.wall[[0, -1], 1] = self.wall[[0, -1], 1].mean()
        self.wall_thickness = float(wall_thickness)
        self._open_end_y = float(self.wall[0, 1])
        self._mouth_x = tuple(sorted((float(self.wall[0, 0]), float(self.wall[-1, 0]))))
        self._starts, self._ends = self.wall[:-1], self.wall[1:]

        # Outward normals: shoelace sign gives the winding; outward is (dy, -dx) for positive area.
        x, y = self.wall[:, 0], self.wall[:, 1]
        area = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
        direction = self._ends - self._starts
        normals = np.column_stack([direction[:, 1], -direction[:, 0]]) * np.sign(area)
        self._normals = normals / np.linalg.norm(normals, axis=1, keepdims=True)

        t = self.wall_thickness
        self._local_segments = [
            SegmentPrimitive(p1=tuple(a + t * n), p2=tuple(b + t * n), thickness=t)
            for a, b, n in zip(self._starts, self._ends, self._normals)
        ]
        self._local_bounds = Bounds2D(
            min_x=float(self.wall[:, 0].min() - 2 * t), min_y=float(self.wall[:, 1].min() - 2 * t),
            max_x=float(self.wall[:, 0].max() + 2 * t), max_y=self._open_end_y,
        )
        self._default_padding = max(24.0, 2.0 * t)
        self._characteristic_width = 2.0 * float(self._clearance(self._grid(100)).max())
        self.seed_position = None if seed_position is None else tuple(np.asarray(seed_position, float) + shift)

    # --- shape queries -----------------------------------------------------------
    @property
    def local_bounds(self) -> Bounds2D:
        return self._local_bounds

    @property
    def default_padding_x(self) -> float:
        return self._default_padding

    @property
    def default_padding_y(self) -> float:
        return self._default_padding

    @property
    def characteristic_width(self) -> float:
        """Twice the largest distance from any inside point to a wall (sets the Brownian jitter scale)."""
        return self._characteristic_width

    @property
    def open_end_y(self) -> float:
        return self._open_end_y

    @property
    def mouth_x(self) -> tuple[float, float]:
        """Left and right ends of the opening (local x)."""
        return self._mouth_x

    def contains(self, local_points) -> np.ndarray:
        """Which local points lie inside the outline (the opening closes it)."""
        return points_in_polygon(local_points, self.wall)

    def wall_distance(self, local_points) -> np.ndarray:
        """Distance from each local point to the nearest wall (the opening is not a wall)."""
        return nearest_on_segments(local_points, self._starts, self._ends)[0]

    def _clearance(self, local_points) -> np.ndarray:
        """Wall distance for points inside, 0 outside."""
        return np.where(self.contains(local_points), self.wall_distance(local_points), 0.0)

    def _grid(self, n: int, step: float | None = None) -> np.ndarray:
        (x0, y0), (x1, y1) = self.wall.min(axis=0), self.wall.max(axis=0)
        if step is None:
            xs, ys = np.linspace(x0, x1, n), np.linspace(y0, y1, n)
        else:
            xs, ys = np.arange(x0, x1 + step, step), np.arange(y0, y1 + step, step)
        gx, gy = np.meshgrid(xs, ys)
        return np.column_stack([gx.ravel(), gy.ravel()])

    def _fits(self, local_points, radii) -> np.ndarray:
        """Whether a disc of each radius sits wholly inside (past the opening: within its span)."""
        local_points = np.asarray(local_points, float).reshape(-1, 2)
        radii = np.broadcast_to(np.asarray(radii, float), (len(local_points),))
        clear = self.wall_distance(local_points) >= radii
        past = local_points[:, 1] > self._open_end_y
        in_span = (local_points[:, 0] >= self._mouth_x[0] + radii) & (local_points[:, 0] <= self._mouth_x[1] - radii)
        return clear & np.where(past, in_span, self.contains(local_points))

    # --- GeometrySpec interface ----------------------------------------------------
    def build(self, space: pymunk.Space, layout: GeometryLayout) -> None:
        for segment in self.preview_primitives(layout):
            _add_world_segment(space, segment)

    def preview_primitives(self, layout: GeometryLayout) -> list[SegmentPrimitive]:
        dx_world, dy_world = layout.world_offset
        return [segment.translated(dx_world, dy_world) for segment in self._local_segments]

    def seed_cell_local_position(self, segment_radius: float) -> tuple[float, float]:
        if self.seed_position is not None:
            return self.seed_position
        grid = self._grid(0, step=max(segment_radius / 2.0, 0.5))
        room = grid[self._clearance(grid) >= 2.0 * segment_radius]
        if len(room) == 0:
            raise ValueError("No room for a cell anywhere inside the outline.")
        top = room[room[:, 1] <= room[:, 1].min() + segment_radius]
        best = top[np.argmin(np.abs(top[:, 0]))]
        return float(best[0]), float(best[1])

    def positions_within_bounds(self, positions, radii, layout: GeometryLayout, *, enforce_open_end_cap: bool) -> bool:
        local = layout.to_local_points(positions)
        if not np.all(self._fits(local, radii)):
            return False
        if enforce_open_end_cap and self.has_exited(
            positions, radii, layout, open_end_y=self.open_end_y, margin=-0.25
        ):
            return False
        return True

    def cell_out_of_bounds(self, positions, radii, layout: GeometryLayout) -> bool:
        local = layout.to_local_points(positions)
        radii = np.broadcast_to(np.asarray(radii, float), (len(local),))
        # A segment centre through a wall (before the opening) is a physics failure.
        above = local[:, 1] <= self._open_end_y
        escaped = above & ~self.contains(local) & (self.wall_distance(local) > 0.25 * radii)
        if np.any(escaped):
            return True
        return self.has_exited(positions, radii, layout, open_end_y=self.open_end_y, margin=0.25)

    def interior_mask(self, layout: GeometryLayout, shape: tuple[int, int], offset: float = 0.0) -> np.ndarray:
        rows = np.arange(int(shape[0]), dtype=np.float64) - float(offset) - layout.world_offset[1]
        cols = np.arange(int(shape[1]), dtype=np.float64) - float(offset) - layout.world_offset[0]
        grid_x, grid_y = np.meshgrid(cols, rows)
        inside = self.contains(np.column_stack([grid_x.ravel(), grid_y.ravel()]))
        return inside.reshape(grid_x.shape)

    def scene_window(self, layout: GeometryLayout, offset: float = 0.0) -> tuple[int, int, int, int]:
        row_start = int(round(layout.world_offset[1] + offset))  # local y = 0: top of the interior
        row_stop = int(round(layout.world_bounds.max_y + offset))
        col_start = int(round(layout.world_bounds.min_x + offset))
        col_stop = int(round(layout.world_bounds.max_x + offset))
        return row_start, row_stop, col_start, col_stop

    def project_body_inside_bounds(self, body, radius: float, layout: GeometryLayout) -> tuple[bool, bool, bool]:
        start = np.array(layout.to_local_point((float(body.position[0]), float(body.position[1]))))
        point = start.copy()
        push = np.zeros(2)
        for _ in range(20):  # in a narrow corner, a push off one wall can land too close to the other
            if self._fits(point, radius)[0]:
                break
            if point[1] > self._open_end_y:
                low, high = self._mouth_x[0] + radius, self._mouth_x[1] - radius
                before = point[0]
                point[0] = np.clip(point[0], low, high) if low <= high else 0.0
                push = np.array([np.sign(point[0] - before), 0.0])
                continue
            distance, nearest, index = nearest_on_segments(point, self._starts, self._ends)
            if distance[0] > 1e-9:
                inward = (point - nearest[0]) / distance[0]
                if not self.contains(point)[0]:
                    inward = -inward
            else:
                inward = -self._normals[index[0]]
            point = nearest[0] + 1.01 * radius * inward  # 1% spare, so corners settle in a few passes
            push = inward
        changed_x, changed_y = bool(point[0] != start[0]), bool(point[1] != start[1])
        projected = changed_x or changed_y
        if projected:
            vec_type = body.position.__class__
            body.position = vec_type(*layout.to_world_point(tuple(point)))
            if hasattr(body, "velocity"):
                velocity = np.array([float(body.velocity[0]), float(body.velocity[1])])
                into_wall = velocity @ push
                if into_wall < 0:
                    velocity = velocity - into_wall * push
                body.velocity = vec_type(float(velocity[0]), float(velocity[1]))
        return projected, changed_x, changed_y
