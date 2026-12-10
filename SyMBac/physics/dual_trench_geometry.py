"""Two parallel mother-machine trenches separated by a septum.

Local frame (same conventions as :class:`TrenchGeometrySpec`): the septum's
centre line is ``x = 0``, the closed-end apexes of both channels are at
``y = 0``, and ``y`` grows towards the shared open end at ``y = w/2 + L``.
The left channel is centred on ``x = -(w + s) / 2`` and the right channel on
``x = +(w + s) / 2``, so the two channels are mirror images about ``x = 0``.
"""

from __future__ import annotations

import numpy as np
import pymunk

from SyMBac.physics.microfluidic_geometry import (
    Bounds2D,
    GeometryLayout,
    GeometrySpec,
    SegmentPrimitive,
    TrenchGeometrySpec,
    segment_creator,
)

#: Collision category bit of the septum. A cell whose shapes' filter mask
#: excludes this bit passes through the septum (see ``septum_crossing``).
SEPTUM_CATEGORY = 1 << 1
#: ``pymunk`` collision type of the septum, for collision callbacks.
SEPTUM_COLLISION_TYPE = 0x5E97


def passes_through_septum(body) -> bool:
    """Whether any shape on ``body`` has the septum masked out of its collisions."""
    return any(not (shape.filter.mask & SEPTUM_CATEGORY) for shape in getattr(body, "shapes", ()))


def _cap_arc(centre_x: float, centre_y: float, inner_radius: float, thickness: float, n_chords: int):
    """Curved closed end: a half polygon of ``n_chords`` joined segments.

    The polygon lies on the ``y < centre_y`` side of ``(centre_x, centre_y)``.
    It is sized so that every chord's midpoint is ``inner_radius + thickness``
    from the centre: with radius ``thickness`` the inner face touches the half
    circle of radius ``inner_radius`` and never comes inside it. Unlike the
    tangent stubs of :class:`TrenchGeometrySpec`, nothing sticks out sideways
    past the ends, which matters next to a thin septum.
    """
    vertex_radius = (inner_radius + thickness) / np.cos(np.pi / (2 * n_chords))
    angles = np.linspace(0.0, np.pi, n_chords + 1)
    xs = centre_x + vertex_radius * np.cos(angles)
    ys = centre_y - vertex_radius * np.sin(angles)
    return [
        SegmentPrimitive(p1=(xs[i], ys[i]), p2=(xs[i + 1], ys[i + 1]), thickness=thickness)
        for i in range(n_chords)
    ]


class DualTrenchGeometrySpec(GeometrySpec):
    """Two mother-machine channels side by side, separated by a full-length septum.

    Parameters
    ----------
    width : float
        Inner width of each channel, in simulation pixels.
    trench_length : float
        Length of the straight part of each channel, in simulation pixels.
    septum_thickness : float
        Full thickness of the wall between the channels, in simulation pixels.
    barrier_thickness : float
        Radius of the outer wall segments, as in :class:`TrenchGeometrySpec`.
    arc_samples : int
        Number of straight segments used to draw each curved closed end.
    exit_fraction : float
        Fraction of a cell's segments that must be beyond the open end before
        it is removed. See :class:`GeometrySpec`.
    septum_opl_scale : float
        How strongly the septum shows in phase contrast, from 0 (looks like the fluid
        in the channels) to 1 (looks like the rest of the PDMS, the default). Real
        septa are thin, below the diffraction limit, and lighter than the PDMS around
        them, so they show less than a full-height wall. Rendering only: the physics
        is unchanged.

    Notes
    -----
    The curved closed ends use a wall radius of at most ``barrier_thickness``,
    reduced when needed so that neither cap reaches past the septum into the
    other channel (just under ``septum_thickness / 2`` for a thin septum).
    """

    def __init__(
        self,
        width: float,
        trench_length: float,
        septum_thickness: float,
        barrier_thickness: float = 10.0,
        arc_samples: int = 50,
        exit_fraction: float = 1.0,
        septum_opl_scale: float = 1.0,
    ):
        super().__init__(exit_fraction=exit_fraction)
        if septum_thickness <= 0:
            raise ValueError("septum_thickness must be > 0.")
        if not 0.0 <= septum_opl_scale <= 1.0:
            raise ValueError("septum_opl_scale must be between 0 and 1.")
        if int(arc_samples) < 2:
            raise ValueError("arc_samples must be >= 2.")
        self.width = float(width)
        self.trench_length = float(trench_length)
        self.septum_thickness = float(septum_thickness)
        self.barrier_thickness = float(barrier_thickness)
        self.arc_samples = int(arc_samples)
        self.septum_opl_scale = float(septum_opl_scale)
        # Largest cap radius whose septum-side end stays clear of the other channel:
        # vertex distance + radius <= w/2 + s (channel centre to the far septum face).
        cos_half = np.cos(np.pi / (2 * self.arc_samples))
        max_cap = ((self.width / 2.0 + self.septum_thickness) * cos_half - self.width / 2.0) / (1.0 + cos_half)
        self.cap_thickness = min(self.barrier_thickness, max_cap)
        self._inner_half_width = self.width / 2.0
        self._open_end_y = self._inner_half_width + self.trench_length
        centre = (self.width + self.septum_thickness) / 2.0
        self._channel_centres = (-centre, centre)
        self._local_segments = self._build_local_segments()
        self._local_bounds = TrenchGeometrySpec._compute_local_bounds(self._local_segments)
        default_padding = max(24.0, 2.0 * self.barrier_thickness, 0.5 * self.width)
        self._default_padding_x = default_padding
        self._default_padding_y = default_padding

    @property
    def local_bounds(self) -> Bounds2D:
        return self._local_bounds

    @property
    def default_padding_x(self) -> float:
        return self._default_padding_x

    @property
    def default_padding_y(self) -> float:
        return self._default_padding_y

    @property
    def characteristic_width(self) -> float:
        """Width of one channel (used to cap transverse Brownian jitter)."""
        return self.width

    @property
    def inner_half_width(self) -> float:
        return self._inner_half_width

    @property
    def open_end_y(self) -> float:
        return self._open_end_y

    @property
    def channel_centres(self) -> tuple[float, float]:
        """Local x of the (left, right) channel centre lines."""
        return self._channel_centres

    def _channel_centre_for(self, x: float) -> float:
        """Centre of the channel on the same side of the septum as ``x``."""
        return self._channel_centres[0] if x < 0.0 else self._channel_centres[1]

    def _build_local_segments(self) -> list[SegmentPrimitive]:
        w, L, t = self.width, self.trench_length, self.barrier_thickness
        top, bottom = w / 2.0, w / 2.0 + L
        outer_x = w + self.septum_thickness / 2.0 + t  # outer wall centre line
        segments = []
        for centre_x in self._channel_centres:
            segments.extend(_cap_arc(centre_x, top, w / 2.0, self.cap_thickness, self.arc_samples))
        segments.extend(
            [
                SegmentPrimitive(p1=(-outer_x, top), p2=(-outer_x, bottom), thickness=t),
                SegmentPrimitive(p1=(outer_x, top), p2=(outer_x, bottom), thickness=t),
                SegmentPrimitive(p1=(0.0, top), p2=(0.0, bottom), thickness=self.septum_thickness / 2.0),
            ]
        )
        self._septum_index = len(segments) - 1
        return segments

    def build(self, space: pymunk.Space, layout: GeometryLayout) -> None:
        """Add the walls to ``space``; the septum gets its own collision category and type."""
        primitives = self.preview_primitives(layout)
        for index, primitive in enumerate(primitives):
            body, shape = segment_creator(primitive.p1, primitive.p2, (0.0, 0.0), primitive.thickness)
            if index == self._septum_index:
                shape.filter = pymunk.ShapeFilter(categories=SEPTUM_CATEGORY)
                shape.collision_type = SEPTUM_COLLISION_TYPE
            space.add(body, shape)

    def preview_primitives(self, layout: GeometryLayout) -> list[SegmentPrimitive]:
        dx_world, dy_world = layout.world_offset
        return [segment.translated(dx_world, dy_world) for segment in self._local_segments]

    def seed_cell_local_position(self, segment_radius: float, channel: str = "left") -> tuple[float, float]:
        """Seed position on a channel's centre line, below its cap.

        Parameters
        ----------
        segment_radius : float
            Radius of the seed cell's segments.
        channel : {"left", "right"}
            Channel to seed. ``Simulation`` seeds its first cell in the left one.
        """
        if channel not in ("left", "right"):
            raise ValueError("channel must be 'left' or 'right'.")
        centre = self._channel_centres[0 if channel == "left" else 1]
        return (centre, self.width / 2.0 + segment_radius * 3.0)

    def channel_of(self, position, layout: GeometryLayout) -> str:
        """Which side of the septum a world-coordinate point is on: ``"left"`` or ``"right"``."""
        local_x, _ = layout.to_local_point((float(position[0]), float(position[1])))
        return "left" if local_x < 0.0 else "right"

    def positions_within_bounds(
        self,
        positions,
        radii,
        layout: GeometryLayout,
        *,
        enforce_open_end_cap: bool,
    ) -> bool:
        """Whether every segment fits inside one of the two channels.

        Each segment is checked against the channel on its side of the septum,
        with the same radius margins as :class:`TrenchGeometrySpec`. A segment
        overlapping the septum or an outer wall fails.
        """
        local_positions = layout.to_local_points(positions)
        radii = np.asarray(radii, dtype=np.float64)
        for (x, y), radius in zip(local_positions, radii):
            centre = self._channel_centre_for(float(x))
            if abs(float(x) - centre) > self.inner_half_width - float(radius):
                return False
            if float(y) < 0.25 * float(radius):
                return False
        if enforce_open_end_cap and self.has_exited(
            positions, radii, layout, open_end_y=self.open_end_y, margin=-0.25
        ):
            return False
        return True

    def cell_out_of_bounds(self, positions, radii, layout: GeometryLayout) -> bool:
        """Same rules as :class:`TrenchGeometrySpec`: above a closed end, or exited."""
        local_positions = layout.to_local_points(positions)
        radii = np.asarray(radii, dtype=np.float64)
        if np.any(local_positions[:, 1] < (-0.25 * radii)):
            return True
        return self.has_exited(positions, radii, layout, open_end_y=self.open_end_y, margin=0.25)

    def interior_mask(self, layout: GeometryLayout, shape: tuple[int, int], offset: float = 0.0) -> np.ndarray:
        """Union of the two capped channels; the septum and walls are ``False``."""
        rows = np.arange(int(shape[0]), dtype=np.float64)
        cols = np.arange(int(shape[1]), dtype=np.float64)
        local_y = rows - float(offset) - layout.world_offset[1]
        local_x = cols - float(offset) - layout.world_offset[0]
        grid_x, grid_y = np.meshgrid(local_x, local_y)
        r = self.inner_half_width
        mask = np.zeros(grid_x.shape, dtype=bool)
        for centre in self._channel_centres:
            rel_x = grid_x - centre
            cap_floor = r - np.sqrt(np.clip(r * r - rel_x * rel_x, 0.0, None))
            mask |= (np.abs(rel_x) <= r) & (grid_y >= cap_floor) & (grid_y <= self.open_end_y)
        return mask

    def cell_region_mask(self, layout: GeometryLayout, shape: tuple[int, int], offset: float = 0.0) -> np.ndarray:
        """Both channels plus the septum: cells crossing over the septum are rendered whole.

        The septum strip runs from the start of the straight walls (local y = width / 2)
        to the open end. The device itself is still drawn from :meth:`interior_mask`, so
        the septum keeps its PDMS appearance underneath the cell.
        """
        return self.interior_mask(layout, shape, offset) | self.septum_mask(layout, shape, offset)

    def septum_mask(self, layout: GeometryLayout, shape: tuple[int, int], offset: float = 0.0) -> np.ndarray:
        """The septum strip, from the start of the straight walls (local y = width / 2) to the open end.

        The renderer draws these pixels with ``septum_opl_scale`` of the PDMS contrast
        (see ``Renderer.generate_PC_OPL``).
        """
        rows = np.arange(int(shape[0]), dtype=np.float64)
        cols = np.arange(int(shape[1]), dtype=np.float64)
        local_y = rows - float(offset) - layout.world_offset[1]
        local_x = cols - float(offset) - layout.world_offset[0]
        grid_x, grid_y = np.meshgrid(local_x, local_y)
        return (np.abs(grid_x) <= self.septum_thickness / 2.0) & (grid_y >= self.inner_half_width) & (
            grid_y <= self.open_end_y
        )

    def scene_window(self, layout: GeometryLayout, offset: float = 0.0) -> tuple[int, int, int, int]:
        """Rows from the closed-end apexes to the wall ends; columns across both outer walls."""
        apex_world_y = layout.world_offset[1]
        row_start = int(round(apex_world_y + offset))
        row_stop = int(round(layout.world_bounds.max_y + offset))
        col_start = int(round(layout.world_bounds.min_x + offset))
        col_stop = int(round(layout.world_bounds.max_x + offset))
        return row_start, row_stop, col_start, col_stop

    def project_body_inside_bounds(self, body, radius: float, layout: GeometryLayout) -> tuple[bool, bool, bool]:
        """Clamp a segment body into the channel on its side of the septum.

        A body that is passing through the septum (:func:`passes_through_septum`)
        is only kept inside the outer walls, so a crossing is not undone.
        """
        local_x, local_y = layout.to_local_point((float(body.position[0]), float(body.position[1])))
        if passes_through_septum(body):
            outer = self.width + self.septum_thickness / 2.0
            min_x, max_x = -outer + radius, outer - radius
        else:
            centre = self._channel_centre_for(local_x)
            min_x = centre - self.inner_half_width + radius
            max_x = centre + self.inner_half_width - radius
        clamped_x = min(max(local_x, min_x), max_x)
        clamped_y = max(local_y, 0.25 * radius)
        changed_x = clamped_x != local_x
        changed_y = clamped_y != local_y
        if changed_x or changed_y:
            vec_type = body.position.__class__
            body.position = vec_type(*layout.to_world_point((clamped_x, clamped_y)))
            if hasattr(body, "velocity"):
                vx, vy = float(body.velocity[0]), float(body.velocity[1])
                body.velocity = vec_type(0.0 if changed_x else vx, 0.0 if changed_y else vy)
        return changed_x or changed_y, changed_x, changed_y
