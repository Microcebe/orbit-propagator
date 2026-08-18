"""Generic ODE integrators."""


def rk4_step(f, t, y, h):
    """One classical RK4 step of y' = f(t, y).

    f : callable f(t, y) -> same shape as y
    t : time [s], y : (m,) state, h : step size [s]
    Returns (m,) state at t + h.
    """
    k1 = f(t, y)
    k2 = f(t + h/2, y + k1*h/2)
    k3 = f(t + h/2, y + k2*h/2)
    k4 = f(t + h, y + h*k3)

    return y + (k1 + 2*k2 + 2*k3 + k4)*h/6
