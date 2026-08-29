import numpy as np


def v_circ(mu, a, i):
    v_c = np.sqrt(mu/a)
    r = np.array([a, 0.0, 0.0])
    v = v_c * np.array([0.0, np.cos(i), np.sin(i)])
    return r,v
