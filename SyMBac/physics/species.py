"""Describe a species in microns and convert it to ``CellConfig`` settings.

``Simulation`` builds its cells' ``CellConfig`` from micron-scale arguments
(``cell_width``, ``cell_max_length``, ...). :class:`Species` describes a cell
type in the same units and applies the same conversions, so a second species
can be given in microns rather than simulation pixels.

Example
-------
>>> e_coli = Species("E. coli", cell_width=1.0, cell_max_length=3.0, max_bend_angle=0.05)
>>> b_subtilis = Species("B. subtilis", cell_width=0.8, cell_max_length=4.5, growth_speed=0.8)
>>> scale = dict(pix_mic_conv=0.065, resize_amount=3)
>>> sim = Simulation(
...     ..., cell_width=1.0, cell_max_length=3.0, pix_mic_conv=0.065, resize_amount=3,
...     cell_config_overrides=e_coli.config_overrides(**scale),
...     extra_hooks={"post_init": [seed_right_channel(
...         geometry, species=b_subtilis.name, config_overrides=b_subtilis.config_overrides(**scale))]},
... )
"""

from __future__ import annotations

from dataclasses import dataclass

# Constants of Simulation.run_simulation's default cell settings (simulation.py),
# repeated here; tests/test_species.py checks the two stay in step.
_GRANULARITY = 4
_REFERENCE_RADIUS = 10.0  # radius_scale = SEGMENT_RADIUS / 10
_PIVOT_JOINT_STIFFNESS = 5_000
_BEND_STIFFNESS = 300_000
_GROWTH_RATE_PER_RADIUS = 0.5


@dataclass(frozen=True)
class Species:
    """A cell type, in microns, for ``CellConfig`` settings that differ between species.

    Parameters
    ----------
    name : str
        Species label (``CellConfig.SPECIES``).
    cell_width : float
        Mean cell width (µm).
    cell_max_length : float
        Mean length at division (µm).
    max_length_std, width_std : float or None
        Standard deviations of division length and width (µm). ``None`` keeps
        the simulation's value.
    growth_speed : float
        Growth rate relative to ``Simulation``'s default rule (``1.0`` = same
        rule as an unmodified simulation, which scales with cell width).
    max_bend_angle : float or None
        Largest bend per joint (radians); larger is floppier. ``None`` keeps
        the simulation's value.
    bend_stiffness : float
        How hard joints resist bending past ``max_bend_angle``, relative to
        ``Simulation``'s default for a cell of this width.
    """

    name: str
    cell_width: float
    cell_max_length: float
    max_length_std: float | None = None
    width_std: float | None = None
    growth_speed: float = 1.0
    max_bend_angle: float | None = None
    bend_stiffness: float = 1.0

    def __post_init__(self):
        if not self.name:
            raise ValueError("name must be a non-empty string.")
        if self.cell_width <= 0 or self.cell_max_length <= 0:
            raise ValueError("cell_width and cell_max_length must be > 0.")
        for field_name in ("max_length_std", "width_std"):
            value = getattr(self, field_name)
            if value is not None and value < 0:
                raise ValueError(f"{field_name} must be >= 0.")
        if self.growth_speed <= 0 or self.bend_stiffness <= 0:
            raise ValueError("growth_speed and bend_stiffness must be > 0.")
        if self.max_bend_angle is not None and self.max_bend_angle <= 0:
            raise ValueError("max_bend_angle must be > 0.")

    def config_overrides(self, pix_mic_conv: float, resize_amount: float) -> dict:
        """``CellConfig`` overrides in simulation pixels.

        Parameters
        ----------
        pix_mic_conv, resize_amount : float
            The values passed to ``Simulation``.

        Returns
        -------
        dict
            For ``Simulation(cell_config_overrides=...)`` or
            ``seed_right_channel(..., config_overrides=...)``.
        """
        scale = resize_amount / pix_mic_conv  # simulation pixels per micron
        radius = self.cell_width * scale / 2.0
        radius_scale = radius / _REFERENCE_RADIUS
        joint_distance = radius / _GRANULARITY
        overrides = {
            "SPECIES": self.name,
            "SEGMENT_RADIUS": radius,
            "BASE_MAX_LENGTH": self.cell_max_length * scale,
            "SEED_CELL_SEGMENTS": max(3, int(self.cell_max_length * 0.5 * scale / joint_distance)),
            "GROWTH_RATE": self.growth_speed * _GROWTH_RATE_PER_RADIUS * radius,
            "PIVOT_JOINT_STIFFNESS": _PIVOT_JOINT_STIFFNESS * radius_scale,
            "STIFFNESS": self.bend_stiffness * _BEND_STIFFNESS * radius_scale,
        }
        if self.max_length_std is not None:
            overrides["MAX_LENGTH_STD"] = max(0.0, self.max_length_std * scale)
        if self.width_std is not None:
            overrides["WIDTH_STD"] = max(0.0, self.width_std * scale)
        if self.max_bend_angle is not None:
            overrides["MAX_BEND_ANGLE"] = float(self.max_bend_angle)
        return overrides
