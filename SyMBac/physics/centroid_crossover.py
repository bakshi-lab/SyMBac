"""Simple septum crossovers for a dual trench, judged by each cell's centroid.

This is the simple model the PI suggested (see ``docs/dual_trench_notes.md``,
"PI feedback"). The goal is training images for snapshot segmentation, so
crossings only need to happen at a realistic rate; how they happen does not
need to be accurate. The pressure-driven model in
:mod:`SyMBac.physics.septum_crossing` is pinned (kept as it is) and is
separate from this one.

Model
-----
1. **Leaky cells.** Each cell rolls once when it is born: the two seed cells
   at ``post_init``, and both parts of a dividing cell at ``post_division``.
   With chance ``leak_fraction`` it is *able* to cross. Nothing pushes it:
   it crosses only if its neighbours shove it sideways.
2. **Occupancy gate.** Once per frame, a cell that is able to cross (and is
   wholly on its own side) is let through the septum only while the far
   channel beside it is empty. "Beside it" means any part of another cell
   past the midline within the cell's own length, plus one cell width either
   end. Being let through means the septum does not collide with it (a
   collision filter); walls and other cells still do. So hops only happen
   into free space, for example near the open end or after lysis (notes:
   Erez's phage example). A crossing never starts beside established cells.
   The gate is checked once per frame, so a cell already part-way across
   stays let through, even if a neighbour moves in.
3. **Settling.** A cell that is wholly on the far side of the septum's
   midline (local x = 0) becomes solid to the septum again and stops being
   able to cross, so it stays in its new channel. A let-through cell that
   divides and rolls "not able" becomes solid the same way, on whichever
   side it is wholly on. Cells become solid only when all segment centres are
   on one side of the midline. Otherwise the septum would push the cell's two
   ends in opposite directions.
4. **Counting (centroid check).** A crossover is logged in :attr:`CentroidCrossover.events`
   when a cell settles on the other side from where it last settled. A
   daughter starts with its mother's side. A cell whose centroid wobbles
   across the midline therefore counts once, and a cell that goes back does
   not count.

Example
-------
>>> crossover = CentroidCrossover(geometry, leak_fraction=0.05, seed=0)
>>> sim = Simulation(
...     ...,
...     geometry=geometry,
...     extra_hooks=crossover.extra_hooks(post_init=[seed_right_channel(geometry, "B")]),
... )
>>> sim.run_simulation()
>>> crossover.crossover_rate  # crossovers per cell per frame
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pymunk

from SyMBac.physics.dual_trench_geometry import SEPTUM_COLLISION_TYPE, SEPTUM_CATEGORY, DualTrenchGeometrySpec
from SyMBac.physics.microfluidic_geometry import GeometryLayout


@dataclass(frozen=True)
class CrossoverEvent:
    """A cell that settled on the other side of the septum from where it last settled.

    Attributes
    ----------
    frame : int
        ``Simulation`` frame index. Recorded frame = ``frame - 2``, because the
        first two frames are warm-up frames that are not recorded.
    cell_id : int
        The cell's ``group_id`` (``CellSnapshot.ID``).
    species : str or None
        The cell's ``CellConfig.SPECIES``.
    from_channel, to_channel : str
        ``"left"`` or ``"right"``.
    y : float
        Local y of the cell's centroid (simulation pixels).
    """

    frame: int
    cell_id: int
    species: str | None
    from_channel: str
    to_channel: str
    y: float


class CentroidCrossover:
    """Septum crossovers by randomly leaky cells, detected with a centroid check.

    Parameters
    ----------
    geometry : DualTrenchGeometrySpec
        The simulation's geometry.
    leak_fraction : float
        Chance in [0, 1] that a newborn cell can pass through the septum.
        ``0`` keeps the septum sealed.
    seed : int or None
        Seed for this object's random number generator.

    Attributes
    ----------
    events : list of CrossoverEvent
        The crossovers in the last run, in order.
    cell_frames : int
        Cells summed over all frames of the last run, warm-up frames included.
        This is the denominator of :attr:`crossover_rate`.
    """

    def __init__(
        self,
        geometry: DualTrenchGeometrySpec,
        leak_fraction: float,
        seed: int | None = None,
    ):
        if not 0.0 <= float(leak_fraction) <= 1.0:
            raise ValueError("leak_fraction must be in [0, 1].")
        self.geometry = geometry
        self.leak_fraction = float(leak_fraction)
        self.seed = seed
        self.layout = GeometryLayout(geometry)  # the same layout Simulation builds from the spec
        self._reset()

    def extra_hooks(self, **more) -> dict:
        """Hooks for ``Simulation(extra_hooks=...)``, merged with any ``more`` hooks.

        Hooks passed in ``more`` (e.g. ``post_init=[seed_right_channel(...)]``)
        run before this object's hooks for the same event. That way both seed
        cells exist when this object rolls for them.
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
    def leaky_cell_ids(self) -> set[int]:
        """IDs of cells the septum currently does not collide with."""
        return set(self._leaky)

    @property
    def able_cell_ids(self) -> set[int]:
        """IDs of cells that rolled "able to cross" and have not crossed yet."""
        return set(self._able)

    @property
    def crossover_rate(self) -> float:
        """Crossovers per cell per frame in the last run (0 before any frame)."""
        return len(self.events) / self.cell_frames if self.cell_frames else 0.0

    # --- hooks -----------------------------------------------------------------

    def _reset(self) -> None:
        self.events: list[CrossoverEvent] = []
        self.cell_frames = 0
        self._rng = np.random.default_rng(self.seed)
        self._able: set[int] = set()  # rolled "able to cross", not crossed yet
        self._leaky: set[int] = set()  # the septum does not collide with these now
        self._settling: set[int] = set()  # leaky, not able: solid once on one side
        self._side: dict[int, str] = {}  # side each cell last settled on
        self._frame = 0

    def _setup(self, sim) -> None:
        """post_init: reset, then roll for the seed cells."""
        self._reset()
        if not any(shape.collision_type == SEPTUM_COLLISION_TYPE for shape in sim.space.shapes):
            raise ValueError("No septum in the simulation space: is the geometry a DualTrenchGeometrySpec?")
        for cell in sim.cells:
            self._side[cell.group_id] = self._centroid_side(cell)
            self._roll(cell)

    def _on_step(self, sim) -> None:
        """post_step: segments added by growth start solid, so re-apply the filter."""
        if self._leaky:
            for cell in sim.cells:
                if cell.group_id in self._leaky:
                    self._set_leaky(cell, True)

    def _on_division(self, mother, daughter) -> None:
        """post_division: both parts roll again; the daughter starts on its mother's side.

        Division gives the daughter's segments a solid filter. A leaky mother's
        daughter is made leaky first, so the roll can settle it safely.
        """
        self._side[daughter.group_id] = self._side.get(mother.group_id, self._centroid_side(mother))
        if mother.group_id in self._leaky:
            self._set_leaky(daughter, True)
        for part in (mother, daughter):
            self._roll(part)

    def _on_frame(self, sim) -> None:
        """post_frame: centroid check; settle (and count) cells that are on one side."""
        live = {cell.group_id: cell for cell in sim.cells}
        for gone in set(self._side) - set(live):  # left the trench or lysed
            self._side.pop(gone)
            for state in (self._able, self._leaky, self._settling):
                state.discard(gone)
        local = {cell_id: self._local_points(cell) for cell_id, cell in live.items()}
        for cell_id, cell in live.items():
            x = local[cell_id][:, 0]
            if not (np.all(x < 0.0) or np.all(x > 0.0)):
                continue  # part-way across: carries on as it is
            home = self._side.setdefault(cell_id, self._centroid_side(cell))
            if self._centroid_side(cell) != home or cell_id in self._settling:
                self._settle(cell)
            elif cell_id in self._able:
                self._set_leaky(cell, self._far_side_free(cell, local))
        self.cell_frames += len(live)
        self._frame += 1

    # --- helpers ---------------------------------------------------------------

    def _roll(self, cell) -> None:
        """Make a newborn cell able to cross with chance ``leak_fraction``."""
        if self.leak_fraction > 0 and self._rng.random() < self.leak_fraction:
            self._able.add(cell.group_id)  # let through by the gate, from the next frame
            self._settling.discard(cell.group_id)
            return
        self._able.discard(cell.group_id)
        if cell.group_id in self._leaky:
            self._settling.add(cell.group_id)  # turns solid once it is on one side
            if self._on_one_side(cell):
                self._settle(cell)

    def _settle(self, cell) -> None:
        """Make a cell that is on one side of the midline solid; log it if that side is new."""
        self._set_leaky(cell, False)
        self._able.discard(cell.group_id)
        side, before = self._centroid_side(cell), self._side.get(cell.group_id)
        if before is not None and side != before:
            self._log(cell, before, side)
        self._side[cell.group_id] = side

    def _set_leaky(self, cell, leaky: bool) -> None:
        group = cell.group_id
        if leaky:
            self._leaky.add(group)
            wanted = pymunk.ShapeFilter(group=group, mask=pymunk.ShapeFilter.ALL_MASKS() ^ SEPTUM_CATEGORY)
        else:
            self._leaky.discard(group)
            self._settling.discard(group)
            wanted = pymunk.ShapeFilter(group=group)
        for segment in cell.physics_representation.segments:
            if segment.shape.filter != wanted:
                segment.shape.filter = wanted

    def _far_side_free(self, cell, local: dict) -> bool:
        """No part of another cell is past the midline beside this cell (its length + one width each end).

        ``local`` maps every live cell's ID to its segment centres in local coordinates.
        """
        cell_id = cell.group_id
        own = local[cell_id]
        far = 1.0 if self._side[cell_id] == "left" else -1.0
        margin = 2.0 * float(max(segment.radius for segment in cell.physics_representation.segments))
        low, high = own[:, 1].min() - margin, own[:, 1].max() + margin
        for other_id, points in local.items():
            if other_id != cell_id:
                beside = (far * points[:, 0] > 0.0) & (points[:, 1] >= low) & (points[:, 1] <= high)
                if beside.any():
                    return False
        return True

    def _local_points(self, cell) -> np.ndarray:
        positions = np.array([tuple(segment.position) for segment in cell.physics_representation.segments])
        return self.layout.to_local_points(positions)

    def _local_x(self, cell) -> np.ndarray:
        positions = np.array([tuple(segment.position) for segment in cell.physics_representation.segments])
        return self.layout.to_local_points(positions)[:, 0]

    def _centroid_side(self, cell) -> str:
        return "left" if float(np.mean(self._local_x(cell))) < 0.0 else "right"

    def _on_one_side(self, cell) -> bool:
        x = self._local_x(cell)
        return bool(np.all(x < 0.0) or np.all(x > 0.0))

    def _log(self, cell, from_channel: str, to_channel: str) -> None:
        positions = np.array([tuple(segment.position) for segment in cell.physics_representation.segments])
        self.events.append(
            CrossoverEvent(
                frame=self._frame,
                cell_id=cell.group_id,
                species=cell.config.SPECIES,
                from_channel=from_channel,
                to_channel=to_channel,
                y=float(np.mean(self.layout.to_local_points(positions)[:, 1])),
            )
        )


def centroid_channel(snapshot, geometry: DualTrenchGeometrySpec, layout: GeometryLayout | None = None) -> str:
    """Which channel a recorded cell is in by its centroid: ``"left"`` or ``"right"``.

    Parameters
    ----------
    snapshot : CellSnapshot
        A recorded cell.
    geometry : DualTrenchGeometrySpec
        The simulation's geometry.
    layout : GeometryLayout or None
        Defaults to the layout ``Simulation`` builds from ``geometry``.
    """
    layout = layout or GeometryLayout(geometry)
    x = layout.to_local_points(np.asarray(snapshot.segment_positions, dtype=np.float64))[:, 0]
    return "left" if float(np.mean(x)) < 0.0 else "right"
