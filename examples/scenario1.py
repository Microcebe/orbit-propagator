import numpy as np
from core import State
from core import Propagator
from forces import PointMassGravity
from forces import Drag
from .plotting import plot_energy

MU = 3.986004418e14

# --- scenario ---
a, e, i = 7000e3, 0.01, np.radians(51.6)
raan, argp, nu = 0.0, 0.0, 0.0

period = 2*np.pi*np.sqrt(a**3/MU)        # 5828.52 s

s0 = State.from_elements(a, e, i, raan, argp, nu, MU)
y0 = np.concatenate([s0.r, s0.v])

# --- run ---
prop = Propagator([PointMassGravity(MU)])
ts, ys = prop.propagate(0.0, 10*period, y0, 10.0)

# --- plot ---
fig = plot_energy(ts, ys, MU, period)
fig.savefig("output/energy.png", dpi=150)