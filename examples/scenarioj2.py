from environment.planets import Planet
from core import State
from core import Propagator
from forces import PointMassGravity
from forces import J2Gravity
import numpy as np

def compute_raan_rate(mu, a, e, i, radius_equatorial, j2):
    n = np.sqrt(mu / a**3)
    p = a*(1 - e**2)

    return -n * j2 * (radius_equatorial / p)**2 * np.cos(i) * 3/2

def compute_argp_rate(mu, a, e, i, radius_equatorial, j2):
    n = np.sqrt(mu / a**3)
    p = a*(1 - e**2)
    
    return n * j2 * (radius_equatorial / p)**2 * (5 * np.cos(i)**2 - 1) * 3/4

def measure_rate(ts, els, column):
    el = np.unwrap(els[:, column]) if column > 1 else els[:, column]
    slope = np.polyfit(ts, el, 1)[0]

    return np.degrees(slope) * 24*3600.0 #deg/day

earth = Planet.load("earth")
MU = earth.mu
RE = earth.radius_equatorial
J2 = earth.j2

a, e, i, raan, argp, nu = 6778e3, 0.0005, np.radians(51.6), 0, 0, 0
s0 = State.from_elements(a, e, i, raan, argp, nu, MU, epoch=None, frame="ECI")
y0 = np.concatenate([s0.r, s0.v])

propagator = Propagator([PointMassGravity(MU), J2Gravity(MU, RE, J2)])
ts, ys = propagator.propagate(0.0, 5*24*3600.0, y0, 10.0)

els = np.empty((ys.shape[0], 6))
for k in range(ys.shape[0]):
    els[k] = State(ys[k, :3], ys[k, 3:], None, "ECI").to_elements(MU)

#-- raan variation --

rate = measure_rate(ts, els, 3)

predicted_rate = compute_raan_rate(MU, a, e, i, RE, J2)
predicted_rate = np.degrees(predicted_rate) * 24*3600.0
print("\n--- raan variations ---")
print(f"rate : {rate} \npredicted rate : {predicted_rate} \nrelative difference : {((rate - predicted_rate)/ predicted_rate) * 100:.2f}%")

# -- a and i peak to peak variations --

a_s = els[:, 0]
a_variation = 100 * (np.max(a_s) - np.min(a_s)) / np.max(a_s)

i_s = els[:, 2]
i_variation = 100 * (np.max(i_s) - np.min(i_s)) / np.max(i_s)
print("\n--- a and i peak to peak variations ---")
print(f"a variation : {a_variation:.2f}% \ni_variation : {i_variation:.2f}%")

# -- argp variation --

rate = measure_rate(ts, els, 4)
    
predicted_rate = compute_argp_rate(MU, a, e, i, RE, J2)
predicted_rate = np.degrees(predicted_rate) * 24*3600.0
print("\n--- raan variations ---")
print(f"rate : {rate} \npredicted rate : {predicted_rate} \nrelative difference : {((rate - predicted_rate)/ predicted_rate) * 100:.2f}%")

# -- sun-synchronous orbits --

earth_rate = 360 / 365.25 #deg/day
target_rate = np.radians(earth_rate) / (24*3600.0) #rad/s
a = 7178e3
e = 0.001
n = np.sqrt(MU / a**3)
p = a*(1 - e**2)

i = np.acos(-target_rate / (n * J2 * (RE / p)**2 * 3/2))
rate = compute_raan_rate(MU, a, e, i, RE, J2)

print("\n--- sun-synchronous orbits ---")
print(f"computed i : {np.degrees(i)} \ncomputed rate (rad/s) : {rate} \nearth rate (deg/day) : {earth_rate} \nrelative difference : {((rate - target_rate)/ target_rate) * 100:.2f}%")
