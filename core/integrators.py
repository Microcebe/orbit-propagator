"""Generic ODE integrators."""
from abc import ABC, abstractmethod
import numpy as np
from scipy.integrate import solve_ivp

class Integrator(ABC):
    @abstractmethod
    def integrate(self, f, t0, t1, y0, dt):
        """f(t,y) -> dy/dt; y0 (m,). Returns ts (N,), ys (N, m)."""

class RK4(Integrator):
    def integrate(self, f, t0, t1, y0, dt):
        n = int((t1 - t0)/dt)
        ts = np.linspace(t0, t0 + n*dt, n+1)
        ys = np.empty((n+1, len(y0)))
        ys[0] = y0
        for k in range(n):
            ys[k+1] = self.step(f, ts[k], ys[k], dt)
        return ts, ys

    def step(self, f, t, y, h):
        """One classical RK4 step of y' = f(t, y).

            f : callable f(t, y) -> same shape as y
            t : time [s], y : (m,) state, h : step size [s]
            Returns (m,) state at t + h.
            """
        k1 = f(t, y)
        k2 = f(t + h / 2, y + k1 * h / 2)
        k3 = f(t + h / 2, y + k2 * h / 2)
        k4 = f(t + h, y + h * k3)

        return y + (k1 + 2 * k2 + 2 * k3 + k4) * h / 6

class SciPyIntegrator(Integrator):
    def __init__(self, method="DOP853", rtol=1e-10, atol=1e-6):
        self.method = method
        self.rtol = rtol
        self.atol = atol

    def integrate(self, f, t0, t1, y0, dt):
        t_eval = np.arange(t0, t1, dt)
        sol = solve_ivp(f,
                        (t0, t1),
                        y0,
                        method=self.method,
                        t_eval=t_eval,
                        rtol=self.rtol,
                        atol=self.atol)
        if sol.success:
            return sol.t, sol.y.T
        raise InterruptedError

