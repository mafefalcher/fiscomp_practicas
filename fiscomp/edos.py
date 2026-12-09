"""Métodos de paso fijo para resolver EDOs, también con VectorND."""

from fiscomp.raices import secante
from fiscomp.vectores import VectorND


def resolver_edo(paso, f, a, b, n, y0):
    """Aplica un método de un paso sobre una malla uniforme de n puntos."""
    if n < 2:
        raise ValueError("la malla necesita n >= 2 puntos")
    h = (b - a) / (n - 1)
    xs = [a + j * h for j in range(n)]
    xs[-1] = b
    ys = [y0]
    for j in range(n - 1):
        ys.append(paso(f, xs[j], ys[j], h))
    return xs, ys


def paso_euler(f, x, y, h):
    """Un paso de Euler hacia adelante."""
    return y + h * f(x, y)


def euler(f, a, b, n, y0):
    """Integra y'=f(x,y) con Euler; admite escalares y VectorND."""
    return resolver_edo(paso_euler, f, a, b, n, y0)


def paso_euler_implicito(f, x, y, h, kmax=50, tol=1e-12):
    """Un paso de Euler hacia atrás para una ecuación escalar."""
    x_nuevo = x + h

    def residuo(z):
        return z - y - h * f(x_nuevo, z)

    z0 = y
    z1 = y + h * f(x, y)
    if z1 == z0:
        z1 = z0 + h
    if residuo(z1) == 0.0:
        return z1
    z, _ = secante(residuo, z0, z1, kmax=kmax, tol=tol)
    if z is None:
        raise ArithmeticError(f"el paso implícito en x={x_nuevo} no convergió")
    return z


def euler_implicito(f, a, b, n, y0):
    """Integra una EDO escalar con Euler hacia atrás."""
    return resolver_edo(paso_euler_implicito, f, a, b, n, y0)


def paso_rk4(f, x, y, h):
    """Un paso de Runge–Kutta clásico de cuarto orden."""
    k0 = h * f(x, y)
    k1 = h * f(x + h / 2, y + k0 / 2)
    k2 = h * f(x + h / 2, y + k1 / 2)
    k3 = h * f(x + h, y + k2)
    return y + (k0 + 2 * k1 + 2 * k2 + k3) / 6


def rk4(f, a, b, n, y0):
    """Integra y'=f(x,y) con RK4; admite escalares y VectorND."""
    return resolver_edo(paso_rk4, f, a, b, n, y0)
