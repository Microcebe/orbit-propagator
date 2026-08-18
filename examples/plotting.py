"""Diagnostic plots. Each returns a Figure without showing or saving it."""

import matplotlib.pyplot as plt
import numpy as np

from core.state import State


def plot_energy(ts, ys, mu, period=None):
    """Relative deviation of specific energy over time.

    ts (N,) [s], ys (N,6) [m, m/s], mu [m^3/s^2], period [s] optional.
    Returns a Figure.
    """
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
    """3D trajectory with the central body drawn to scale.

    ys (N,6) [m, m/s], radius [m]. Returns a Figure.
    """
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


def plot_elements(ts, ys, mu, period=None):
    """Six stacked panels of the Keplerian elements over time.

    ts (N,) [s], ys (N,6) [m, m/s], mu [m^3/s^2], period [s] optional.
    Returns a Figure with a in km and the angles unwrapped, in degrees.
    """
    a = np.empty_like(ts)
    e = np.empty_like(ts)
    i = np.empty_like(ts)
    raan = np.empty_like(ts)
    argp = np.empty_like(ts)
    nu = np.empty_like(ts)

    for k in range(ts.size):
        state = State(ys[k, :3], ys[k, 3:], epoch=None, frame="ECI")
        a[k], e[k], i[k], raan[k], argp[k], nu[k] = state.to_elements(mu)

    raan = np.unwrap(raan)
    argp = np.unwrap(argp)
    nu = np.unwrap(nu)

    x = ts/period if period else ts

    fig, axes = plt.subplots(6, 1, sharex=True, figsize=(8, 10))
    pairs = [(a/1e3, "a [km]"),
            (e, "e"),
            (np.degrees(i), "i [deg]"),
            (np.degrees(raan), "Ω [deg]"),
            (np.degrees(argp), "ω [deg]"),
            (np.degrees(nu), "ν [deg]")]

    for ax, (y, lab) in zip(axes, pairs):
        ax.plot(x, y, lw=0.8)
        ax.set_ylabel(lab)
        ax.grid(True, alpha=0.3)

    axes[-1].set_xlabel("orbits" if period else "time [s]")
    return fig
