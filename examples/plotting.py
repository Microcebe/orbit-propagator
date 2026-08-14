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

