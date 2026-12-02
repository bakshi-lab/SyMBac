"""Pressure-triggered crossings of a dual-trench septum, and channel occupancy counts.

Model (design notes A7, A8, A9): the septum is a PDMS barrier that is too low
in places, so cells pressed against it can slip over. Cells only respond to
what they physically touch; nothing checks the far side in advance. In the 2D
physics a crossing is a blind "try and see":

1. **Pressing** is measured every physics step: the contact impulse between
   each cell and the septum (a ``pymunk`` collision callback).
2. **Trying**: once per frame, each cell that pressed on the septum starts an
   attempt with chance ``permeability * press / typical_press``, where the
   typical press is the median over the cells pressing in that frame.
3. **Climbing**: the septum stops colliding with that cell (collision filter)
   and a sideways push moves it towards the other channel, at a speed that
   would take ``crossing_frames`` frames unobstructed, so attempts are
   recorded part-way. The push is at most ``push_strength`` times a typical
   press on the septum. Walls and other cells still collide with the cell, so
   where the far side yields it wedges in, and where the far side pushes back
   harder it stalls. The push stands in for the 3D climb over the barrier,
   which 2D forces cannot produce.
4. **Energy barrier** (design notes A10, A11): once the cell's centre is past
   the middle of the septum it is committed and drops towards the far
   channel. Balancing on top of a barrier is unstable, so no cell stays
   there: an attempt that has not passed the middle within
   ``give_up_frames`` of starting, or a committed cell that has not got into
   the far channel within ``give_up_frames`` of committing, falls back into
   its own channel (``None``: never give up; cells can stay on the barrier).
5. **Dividing mid-attempt**: each part goes downhill by where its own centre
   is: past the middle, it drops to the far side; not past, it continues the
   attempt; clear of the septum on its own side, it stays there. Parts keep
   their mother's clock, so a lineage cannot live on the barrier.

Example
-------
>>> crossing = SeptumCrossing(geometry, permeability=0.02, seed=0)
>>> sim = Simulation(
...     ...,
...     geometry=geometry,
...     cell_config_overrides={"SPECIES": "A"},
...     extra_hooks=crossing.extra_hooks(post_init=[seed_right_channel(geometry, "B")]),
... )
>>> sim.run_simulation()
>>> counts = wrong_channel_counts(sim.cell_timeseries, geometry)
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
import pandas as pd
import pymunk

from SyMBac.physics.dual_trench_geometry import (
    SEPTUM_CATEGORY,
    SEPTUM_COLLISION_TYPE,
    DualTrenchGeometrySpec,
)
from SyMBac.physics.microfluidic_geometry import GeometryLayout


@dataclass(frozen=True)
class CrossingEvent:
    """One step in a cell's crossing attempt.

    Attributes
    ----------
    frame : int
        ``Simulation`` frame index. Recorded frame = ``frame - 2``, because the
        first two frames are warm-up frames that are not recorded.
    cell_id : int
        The cell's ``group_id`` (``CellSnapshot.ID``).
    species : str or None
        The cell's ``CellConfig.SPECIES``.
    kind : str
        ``"start"``; ``"commit"`` (centre past the middle of the septum, now
        dropping to ``to_channel``); ``"give_up"`` (out of time, falling back
        towards ``to_channel``, its own channel); ``"finish"`` (clear of the septum in
        ``to_channel``); ``"inherit"`` (a daughter born over the septum
        continues); ``"stay"`` (after a division, this part was clear on its
        own side and stays there).
    from_channel, to_channel : str
        ``"left"`` or ``"right"``.
    y : float
        Local y of the cell's centroid (simulation pixels) at the event.
    """

    frame: int
    cell_id: int
    species: str | None
    kind: str
    from_channel: str
    to_channel: str
    y: float


@dataclass
class _Attempt:
    origin: str
    started: int  # frame
    phase: str = "climb"  # "climb" or "drop" (both time out), "fall" (going back)
    committed: int | None = None  # frame the centre passed the middle

    @property
    def towards_far(self) -> float:
        """+1 if the far channel is on the right, -1 if on the left."""
        return 1.0 if self.origin == "left" else -1.0

    @property
    def direction(self) -> float:
        return -self.towards_far if self.phase == "fall" else self.towards_far


def _other(channel: str) -> str:
    return "right" if channel == "left" else "left"


class SeptumCrossing:
    """Pressure-triggered, "try and see" crossings of a :class:`DualTrenchGeometrySpec` septum.

    Parameters
    ----------
    geometry : DualTrenchGeometrySpec
        The geometry passed to ``Simulation(geometry=...)``.
    permeability : float
        Chance per frame that a cell pressing on the septum as hard as a
        typical pressing cell tries to cross, in ``[0, 1]``. ``0`` seals the
        septum. Harder-pressing cells are proportionally more likely to try.
    push_strength : float
        Largest sideways push of a climbing cell, as a multiple of a typical
        press on the septum: how hard a cell can shove the far side to make
        room. To calibrate against real data (design notes Q3, A9).
    crossing_frames : float
        Frames an unobstructed crossing takes (sets the push's target speed).
    give_up_frames : int or None
        Frames a climbing cell has to get its centre past the middle of the
        septum, and then a committed cell has to get into the far channel;
        otherwise it falls back into its own channel. ``None``: never give
        up, so cells can stay on the barrier indefinitely.
    seed : int or None
        Seed for this object's random number generator.

    Attributes
    ----------
    events : list of CrossingEvent
        Everything that happened in the last run, in order.
    """

    def __init__(
        self,
        geometry: DualTrenchGeometrySpec,
        permeability: float,
        push_strength: float = 10.0,
        crossing_frames: float = 3,
        give_up_frames: int | None = 10,
        seed: int | None = None,
    ):
        if not 0.0 <= float(permeability) <= 1.0:
            raise ValueError("permeability must be in [0, 1].")
        if float(push_strength) <= 0:
            raise ValueError("push_strength must be > 0.")
        if float(crossing_frames) <= 0:
            raise ValueError("crossing_frames must be > 0.")
        if give_up_frames is not None and (isinstance(give_up_frames, bool) or int(give_up_frames) < 1):
            raise ValueError("give_up_frames must be a positive integer or None.")
        self.geometry = geometry
        self.permeability = float(permeability)
        self.push_strength = float(push_strength)
        self.crossing_frames = float(crossing_frames)
        self.give_up_frames = None if give_up_frames is None else int(give_up_frames)
        self.seed = seed
        self.layout = GeometryLayout(geometry)  # the same layout Simulation builds from the spec
        self.distance = geometry.width + geometry.septum_thickness  # channel centre to channel centre
        self._reset()

    def extra_hooks(self, **more) -> dict:
        """Hooks for ``Simulation(extra_hooks=...)``, merged with any ``more`` hooks.

        Hooks passed in ``more`` (e.g. ``post_init=[seed_right_channel(...)]``)
        run before this object's hooks for the same event.
        """
        own = {
            "post_init": [self._setup],
            "post_step": [self._on_step],
            "post_division": [self._on_division],
            "post_frame": [self._on_frame],
        }
        merged = {event: list(hooks) for event, hooks in more.items()}
        for event, hooks in own.items():
            merged[event] = merged.get(event, []) + hooks
        return merged

    @property
    def crossing_cell_ids(self) -> set[int]:
        """IDs of cells currently attempting a crossing (or falling back)."""
        return set(self._attempts)

    # --- hooks -----------------------------------------------------------------

    def _reset(self) -> None:
        self.events: list[CrossingEvent] = []
        self._rng = np.random.default_rng(self.seed)
        self._press: dict[int, float] = {}
        self._attempts: dict[int, _Attempt] = {}
        self._frame = 0
        self._steps_this_frame = 0
        self._steps_per_frame: int | None = None
        self._typical_step_impulse = 0.0

    def _setup(self, sim) -> None:
        """post_init: reset state and measure contacts with the septum."""
        self._reset()
        if not any(shape.collision_type == SEPTUM_COLLISION_TYPE for shape in sim.space.shapes):
            raise ValueError("No septum in the simulation space: is the geometry a DualTrenchGeometrySpec?")
        sim.space.on_collision(SEPTUM_COLLISION_TYPE, None, post_solve=self._record_press)

    def _record_press(self, arbiter, space, data) -> None:
        impulse = float(arbiter.total_impulse.length)
        for shape in arbiter.shapes:
            if shape.collision_type != SEPTUM_COLLISION_TYPE:
                group = shape.filter.group
                self._press[group] = self._press.get(group, 0.0) + impulse

    def _on_step(self, sim) -> None:
        """post_step: push climbing cells and finish those that are clear."""
        self._steps_this_frame += 1
        if not self._attempts:
            return
        speed = self.distance / (self.crossing_frames * (self._steps_per_frame or 1) * sim.dt)
        for cell in sim.cells:
            attempt = self._attempts.get(cell.group_id)
            if attempt is None:
                continue
            self._set_passing(cell, True)  # segments added by growth start with the default filter
            if attempt.phase == "climb" and self._past_middle(cell, attempt):
                attempt.phase, attempt.committed = "drop", self._frame
                self._log(cell, "commit", attempt.origin, _other(attempt.origin))
            if self._is_clear(cell, attempt.direction):
                self._finish(cell, attempt)
                continue
            bodies = [segment.body for segment in cell.physics_representation.segments]
            # Accelerate towards the target speed, by at most push_strength typical presses per step.
            max_dv = self.push_strength * self._typical_step_impulse / sum(body.mass for body in bodies)
            for body in bodies:
                vx = float(body.velocity[0])
                dv = float(np.clip(attempt.direction * speed - vx, -max_dv, max_dv))
                body.velocity = (vx + dv, float(body.velocity[1]))

    def _on_division(self, mother, daughter) -> None:
        """post_division: each part goes downhill by where its own centre is."""
        attempt = self._attempts.get(mother.group_id)
        if attempt is None:
            return
        at_home = {part: self._is_clear(part, -attempt.towards_far) for part in (mother, daughter)}
        if all(at_home.values()):
            at_home[mother] = False  # divided before reaching the septum: the mother carries on
        for part in (mother, daughter):
            if at_home[part]:
                self._attempts.pop(part.group_id, None)
                self._set_passing(part, False)
                self._log(part, "stay", _other(attempt.origin), attempt.origin)
                continue
            part_attempt = replace(attempt)  # same clock as the mother
            if part_attempt.phase == "climb" and self._past_middle(part, part_attempt):
                part_attempt.phase, part_attempt.committed = "drop", attempt.started
            self._attempts[part.group_id] = part_attempt
            self._set_passing(part, True)
            if part is daughter:
                self._log(part, "inherit", self._departure(part_attempt), self._target(part_attempt))

    def _on_frame(self, sim) -> None:
        """post_frame: time out attempts, start new ones, reset the press totals."""
        if self._steps_per_frame is None:
            self._steps_per_frame = self._steps_this_frame
        self._steps_this_frame = 0
        live = {cell.group_id: cell for cell in sim.cells}
        for cell_id in [cell_id for cell_id in self._attempts if cell_id not in live]:
            del self._attempts[cell_id]  # left the trench or lysed mid-attempt
        self._advance_attempts(live)
        self._start_attempts(live)
        self._press.clear()
        self._frame += 1

    def _advance_attempts(self, live) -> None:
        """Once per frame: time out attempts (see ``give_up_frames``)."""
        if self.give_up_frames is not None:
            for cell_id, attempt in self._attempts.items():
                since = attempt.started if attempt.phase == "climb" else attempt.committed
                if attempt.phase != "fall" and self._frame - since >= self.give_up_frames:
                    attempt.phase = "fall"
                    self._log(live[cell_id], "give_up", _other(attempt.origin), attempt.origin)

    def _start_attempts(self, live) -> None:
        """Once per frame: pressing cells try to climb, with pressure-weighted chance."""
        pressing = {
            cell_id: press
            for cell_id, press in self._press.items()
            if press > 0 and cell_id in live and cell_id not in self._attempts
        }
        if pressing:
            typical = float(np.median(list(pressing.values())))
            self._typical_step_impulse = typical / max(self._steps_per_frame, 1)
            if self.permeability > 0:
                for cell_id in sorted(pressing):
                    chance = min(1.0, self.permeability * pressing[cell_id] / typical)
                    if self._rng.random() < chance:
                        self._start(live[cell_id])

    # --- helpers ---------------------------------------------------------------

    def _start(self, cell) -> None:
        origin = "left" if float(np.mean(self._local_x(cell))) < 0 else "right"
        self._attempts[cell.group_id] = _Attempt(origin=origin, started=self._frame)
        self._set_passing(cell, True)
        self._log(cell, "start", origin, _other(origin))

    def _finish(self, cell, attempt: _Attempt) -> None:
        del self._attempts[cell.group_id]
        self._set_passing(cell, False)
        self._log(cell, "finish", self._departure(attempt), self._target(attempt))

    @staticmethod
    def _target(attempt: _Attempt) -> str:
        return attempt.origin if attempt.phase == "fall" else _other(attempt.origin)

    @staticmethod
    def _departure(attempt: _Attempt) -> str:
        return _other(attempt.origin) if attempt.phase == "fall" else attempt.origin

    def _past_middle(self, cell, attempt: _Attempt) -> bool:
        """The cell's centre is past the middle of the septum, towards the far channel."""
        return attempt.towards_far * float(np.mean(self._local_x(cell))) > 0.0

    def _is_clear(self, cell, direction: float) -> bool:
        """Every segment is at least one radius past the septum face on the ``direction`` side."""
        radii = np.array([segment.radius for segment in cell.physics_representation.segments])
        return bool(np.all(direction * self._local_x(cell) >= self.geometry.septum_thickness / 2.0 + radii))

    def _local_x(self, cell) -> np.ndarray:
        positions = np.array([tuple(segment.position) for segment in cell.physics_representation.segments])
        return self.layout.to_local_points(positions)[:, 0]

    @staticmethod
    def _set_passing(cell, passing: bool) -> None:
        group = cell.group_id
        wanted = (
            pymunk.ShapeFilter(group=group, mask=pymunk.ShapeFilter.ALL_MASKS() ^ SEPTUM_CATEGORY)
            if passing
            else pymunk.ShapeFilter(group=group)
        )
        for segment in cell.physics_representation.segments:
            if segment.shape.filter != wanted:
                segment.shape.filter = wanted

    def _log(self, cell, kind: str, from_channel: str, to_channel: str) -> None:
        positions = np.array([tuple(segment.position) for segment in cell.physics_representation.segments])
        y = float(np.mean(self.layout.to_local_points(positions)[:, 1]))
        self.events.append(
            CrossingEvent(
                frame=self._frame,
                cell_id=cell.group_id,
                species=cell.config.SPECIES,
                kind=kind,
                from_channel=from_channel,
                to_channel=to_channel,
                y=y,
            )
        )



def classify_channel(snapshot, geometry: DualTrenchGeometrySpec, layout: GeometryLayout | None = None) -> str:
    """Where a recorded cell is: ``"left"``, ``"right"`` or ``"crossing"``.

    A cell is in a channel when every segment centre is on that side of the
    septum, clear of it; otherwise (any segment centre over the septum, or
    segments on both sides) it is part-way across.
    """
    layout = layout or GeometryLayout(geometry)
    x = layout.to_local_points(np.asarray(snapshot.segment_positions, dtype=np.float64))[:, 0]
    half = geometry.septum_thickness / 2.0
    if np.all(x < -half):
        return "left"
    if np.all(x > half):
        return "right"
    return "crossing"


def wrong_channel_counts(
    cell_timeseries,
    geometry: DualTrenchGeometrySpec,
    layout: GeometryLayout | None = None,
    home_channels: dict | None = None,
) -> pd.DataFrame:
    """Per recorded frame and species: how many cells are home, crossing, or in the wrong channel.

    Parameters
    ----------
    cell_timeseries : list of list of CellSnapshot
        ``Simulation.cell_timeseries``.
    geometry : DualTrenchGeometrySpec
        The simulation's geometry.
    layout : GeometryLayout or None
        Defaults to the layout ``Simulation`` builds from ``geometry``.
    home_channels : dict or None
        ``{species: "left" | "right"}``. By default each species' home is the
        channel its cells occupy in the first recorded frame.

    Returns
    -------
    pandas.DataFrame
        Columns ``frame``, ``species``, ``total``, ``in_home_channel``,
        ``crossing``, ``in_other_channel``.
    """
    layout = layout or GeometryLayout(geometry)
    if home_channels is None:
        home_channels = {}
        for snap in cell_timeseries[0] if cell_timeseries else []:
            place = classify_channel(snap, geometry, layout)
            if home_channels.setdefault(snap.species, place) != place or place == "crossing":
                raise ValueError(
                    f"Cannot infer the home channel of species {snap.species!r} from the first "
                    "frame; pass home_channels explicitly."
                )
    rows = []
    for frame, snapshots in enumerate(cell_timeseries):
        counts = {species: [0, 0, 0, 0] for species in home_channels}
        for snap in snapshots:
            if snap.species not in home_channels:
                raise ValueError(f"No home channel for species {snap.species!r}.")
            place = classify_channel(snap, geometry, layout)
            row = counts[snap.species]
            row[0] += 1
            if place == "crossing":
                row[2] += 1
            elif place == home_channels[snap.species]:
                row[1] += 1
            else:
                row[3] += 1
        for species, (total, home, crossing, other) in counts.items():
            rows.append((frame, species, total, home, crossing, other))
    return pd.DataFrame(
        rows, columns=["frame", "species", "total", "in_home_channel", "crossing", "in_other_channel"]
    )
