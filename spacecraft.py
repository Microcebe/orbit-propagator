from dataclasses import dataclass

@dataclass(frozen=True)
class Spacecraft:
    area: float
    mass: float
    cd: float
    cr: float