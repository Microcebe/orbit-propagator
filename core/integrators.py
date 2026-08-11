def rk4_step(f, t, y, h):
    k1 = f(t, y)
    k2 = f(t + h/2, y + k1*h/2)
    k3 = f(t + h/2, y + k2*h/2)
    k4 = f(t + h, y + h*k3)

    return y + (k1 + 2*k2 + 2*k3 + k4)*h/6