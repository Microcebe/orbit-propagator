import numpy as np
from core.state import State
from core.propagator import Propagator
from forces.point_mass import PointMassGravity
from forces.drag import Drag
from forces.j2 import J2Gravity
from .plotting import plot_energy
from .plotting import plot_orbit_3d
from .plotting import plot_elements
from environment.planets import Planet
from spacecraft import Spacecraft
from environment.atmosphere import Atmosphere 

planet = Planet.load("earth")
spacecraft = Spacecraft(0.01, 1.33, 2.2, 1.3)
MU = planet.mu


# --- scenario ---
a, e, i = 7000e3, 0.01, np.radians(51.6)
raan, argp, nu = 0.0, 0.0, 0.0

period = 2*np.pi*np.sqrt(a**3/MU)

s0 = State.from_elements(a, e, i, raan, argp, nu, MU)
y0 = np.concatenate([s0.r, s0.v])

# --- run ---
prop = Propagator([PointMassGravity(MU)])#, Drag(Atmosphere(planet.atmosphere), spacecraft, planet.radius_mean, planet.omega)])
ts, ys = prop.propagate(0.0, 10*period, y0, 10.0)
# --- plot ---
fig1 = plot_energy(ts, ys, MU, period)
fig1.savefig("output/energy.png", dpi=150)

fig2 = plot_orbit_3d(ys, planet.radius_equatorial)
fig2.savefig("output/orbit.png", dpi=150)

fig3 = plot_elements(ts, ys, MU, period)
fig3.savefig("output/elements.png", dpi=150)

# -- j2 gravity testing --
j2 = J2Gravity(MU, planet.radius_equatorial, planet.j2)
pmg = PointMassGravity(MU)
j2_a = j2.acceleration(0,state=s0)
pmg_a = pmg.acceleration(0,state=s0)
print(j2_a, pmg_a)
print(j2_a/pmg_a) # - 1e3