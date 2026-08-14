import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path


@dataclass(frozen=True)
class AtmosphereParams:
    rho_0: float
    h_0: float
    scale_height: float

@dataclass(frozen=True)
class Planet:
    name: str
    mu: float
    radius_equatorial: float
    radius_mean: float
    omega: float
    j2: float
    atmosphere: AtmosphereParams | None = None

    @classmethod
    @lru_cache(maxsize=None)
    def load(cls, name: str) -> "Planet":
        key = name.strip().lower()
        path = Path(__file__).parent / "planets.json"

        with open(path) as f :
            db = json.load(f)

        bodies = {k: v for k,v in db.items() if not k.startswith("_")}
        if key not in bodies:
            raise ValueError(f"Unknown planet '{name}'. Available : {sorted(bodies)}")

        fields = {k: v for k,v in db[key].items() if not k.startswith("_")}
        atmos = fields.pop("atmosphere", None)

        return cls(
            name = key,
            atmosphere = AtmosphereParams(**atmos) if atmos else None,
            **fields
        )

if __name__ == "__main__":
    earth = Planet.load("earth")
    print(earth.mu, earth.atmosphere.scale_height)
    print(Planet.load("moon").atmosphere)      # None
    print(Planet.load("earth") is Planet.load("EARTH")) 
    Planet.load("pluto")                       # ValueError listing the four bodies