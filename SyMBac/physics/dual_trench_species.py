"""Seed a second species in the right channel of a dual-trench device.

``Simulation`` seeds one cell, in the left channel, from its cell
configuration. :func:`seed_right_channel` returns a ``post_init`` hook that
adds a second seed cell in the right channel with its own species label and
optional physical settings. Daughters inherit their mother's ``CellConfig``,
so every descendant keeps its species.

Example
-------
>>> geometry = DualTrenchGeometrySpec(width=..., trench_length=..., septum_thickness=...)
>>> sim = Simulation(
...     ...,
...     geometry=geometry,
...     cell_config_overrides={"SPECIES": "A"},
...     extra_hooks={"post_init": [seed_right_channel(geometry, species="B")]},
... )
"""

from __future__ import annotations

from dataclasses import replace

from SyMBac.physics.dual_trench_geometry import DualTrenchGeometrySpec
from SyMBac.physics.microfluidic_geometry import GeometryLayout
from SyMBac.physics.simcell import SimCell


def seed_right_channel(geometry: DualTrenchGeometrySpec, species: str, config_overrides: dict | None = None):
    """Make a ``post_init`` hook that seeds ``species`` in the right channel.

    The new seed's ``CellConfig`` is the first seed's config with
    ``SPECIES=species``, the right-channel start position, and any
    ``config_overrides`` applied (simulation-pixel units, like ``CellConfig``).

    Parameters
    ----------
    geometry : DualTrenchGeometrySpec
        The geometry passed to ``Simulation(geometry=...)``.
    species : str
        Species label for the right-channel population.
    config_overrides : dict or None
        ``CellConfig`` fields that differ for this species, e.g.
        ``{"MAX_BEND_ANGLE": 0.05}``, or ``Species(...).config_overrides(...)``
        to give the species in microns (``SyMBac.physics.species``). A
        ``"SPECIES"`` entry must equal ``species``.

    Returns
    -------
    callable
        A hook taking the ``Simulator``, for ``extra_hooks={"post_init": [...]}``.

    Raises
    ------
    ValueError
        At hook time, if the first seed has no species label (set it with
        ``cell_config_overrides={"SPECIES": ...}``) or uses the same label.
    """
    overrides = dict(config_overrides or {})
    if overrides.pop("SPECIES", species) != species:
        raise ValueError("config_overrides['SPECIES'] must match species.")
    if "START_POS" in overrides:
        raise ValueError("config_overrides cannot set START_POS; it is set by this hook.")
    # Same layout Simulation builds from the spec (GeometryLayout is deterministic).
    layout = GeometryLayout(geometry)

    def seed_species_in_right_channel(sim) -> None:
        first_config = sim.colony.cells[0].config
        if first_config.SPECIES is None:
            raise ValueError(
                "The left-channel seed has no species label. Pass "
                "cell_config_overrides={'SPECIES': ...} to Simulation."
            )
        if first_config.SPECIES == species:
            raise ValueError(f"Both channels would be seeded with species {species!r}.")
        config = replace(first_config, **overrides)
        start = layout.to_world_point(
            geometry.seed_cell_local_position(config.SEGMENT_RADIUS, channel="right")
        )
        config = replace(config, SPECIES=species, START_POS=start)
        cell = SimCell(sim.space, config=config, start_pos=config.START_POS, group_id=sim.next_group_id)
        sim.colony.add_cell(cell)
        sim.next_group_id += 1

    return seed_species_in_right_channel
