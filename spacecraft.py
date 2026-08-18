"""Physical properties of the simulated vehicle."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Spacecraft:
    """Bulk properties used by the surface-force models.

    area [m^2], mass [kg], cd [-] (~2.2 in free-molecular flow),
    cr [-] radiation pressure coefficient (~1.3).
    """

    area: float
    mass: float
    cd: float
    cr: float
