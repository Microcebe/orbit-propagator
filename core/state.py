"""Orbital state and Cartesian <-> Keplerian conversions. SI units."""

import numpy as np


class State:
    """Position and velocity at one instant.

    r, v  : (3,) [m], [m/s] in `frame`
    epoch : time tag
    frame : frame label, e.g. "ECI"
    """

    def __init__(self, r: np.ndarray, v: np.ndarray, epoch, frame):
        """r, v : array_like (3,) [m], [m/s]."""
        self.r = np.asarray(r, dtype=float)
        self.v = np.asarray(v, dtype=float)
        self.epoch = epoch
        self.frame = frame

    @classmethod
    def from_elements(cls, a, e, i, raan, argp, nu, mu, epoch=None, frame="ECI"):
        """Keplerian elements -> State.

        a [m], e [-], i/raan/argp/nu [rad], mu = GM [m^3/s^2].
        Returns a State with r, v of shape (3,).
        """
        p = a*(1-e**2)

        r_mag = p / (1 + e * np.cos(nu))
        r_pqw = r_mag * np.array([np.cos(nu), np.sin(nu), 0.0])
        v_pqw = np.sqrt(mu/p) * np.array([-np.sin(nu), e + np.cos(nu), 0.0])
        R = rot_z(raan) @ rot_x(i) @ rot_z(argp)
        return cls(R @ r_pqw, R @ v_pqw, epoch, frame)

    def to_elements(self, mu):
        """State -> Keplerian elements.

        mu = GM [m^3/s^2].
        Returns (a [m], e [-], i, raan, argp, nu [rad]).
        Undefined for e = 0 or i = 0.
        """
        r_mag = np.linalg.norm(self.r)
        v2 = np.dot(self.v, self.v)
        rv = np.dot(self.r, self.v)

        h = np.cross(self.r, self.v)
        h_mag = np.linalg.norm(h)
        n = np.cross(np.array([0.0, 0.0, 1.0]), h)

        e_vec = ((v2 - mu / r_mag) * self.r - rv * self.v) / mu
        e = np.linalg.norm(e_vec)

        energy = v2 / 2 - mu / r_mag
        a = -mu / (2 * energy)

        i    = np.arctan2(np.linalg.norm(h[:2]), h[2])
        raan = np.arctan2(n[1], n[0])
        h_hat = h / h_mag
        argp = np.arctan2(np.dot(np.cross(n, e_vec), h_hat), np.dot(n, e_vec))
        nu = np.arctan2(rv * h_mag / mu, np.dot(e_vec, self.r))
        raan = raan % (2*np.pi)
        argp = argp % (2*np.pi)
        nu = nu % (2*np.pi)

        return a, e, i, raan, argp, nu


def rot_z(t):
    """Rotation matrix about z by t [rad] -> (3,3)."""
    c, s = np.cos(t), np.sin(t)
    return np.array([[c, -s, 0],
                     [s,  c, 0],
                     [0,  0, 1]])


def rot_x(t):
    """Rotation matrix about x by t [rad] -> (3,3)."""
    c, s = np.cos(t), np.sin(t)
    return np.array([[1, 0, 0],
                     [0,  c, -s],
                     [0,  s, c]])
