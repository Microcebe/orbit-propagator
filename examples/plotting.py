import matplotlib.pyplot as plt
import numpy as np
from core.propagator import Propagator

def plot_energy(ts, ys, mu, period=None):
    r = np.linalg.norm(ys[:, :3], axis=1)
    v2 = np.sum(ys[:, 3:]**2, axis=1)
    E = v2/2 - mu/r

    E_rel = (E - E[0]) / abs(E[0])
    x = ts/period if period else ts

    fig, ax = plt.subplots()
    ax.plot(x, E_rel)
    ax.set_xlabel("orbits" if period else "time [s]")
    ax.set_ylabel("relative energy error")
    ax.axhline(0, color="k", lw=0.5)       # reference line at zero
    ax.grid(True, alpha=0.3)
    return fig

def plot_orbit_3d(ys, radius):

    fig = plt.figure(figsize=(7,7))
    ax = fig.add_subplot(projection='3d')

    norm_coeff = 1e3
    ax.plot(ys[:, 0]/norm_coeff, ys[:, 1]/norm_coeff, ys[:, 2]/norm_coeff, lw=0.8)
    u = np.linspace(0, 2*np.pi, 40)
    v = np.linspace(0, np.pi, 20)
    R = radius/1e3
    ax.plot_wireframe(R*np.outer(np.cos(u), np.sin(v)),
                      R*np.outer(np.sin(u), np.sin(v)),
                      R*np.outer(np.ones_like(u), np.cos(v)),
                      color="gray", lw=0.3, alpha=0.5)

    lim = np.abs(ys[:, :3]).max()/norm_coeff
    ax.set_box_aspect([1, 1, 1])
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
    ax.set_xlabel("x [km]"); ax.set_ylabel("y [km]"); ax.set_zlabel("z [km]")
    return fig