"""Métodos para encontrar ceros reales o complejos de funciones."""

from fiscomp.funciones_especiales import raiz_cuadrada


def cambio_relativo(x_viejo, x_nuevo):
    """Cambio relativo entre dos aproximaciones consecutivas."""
    return abs((x_nuevo - x_viejo) / x_nuevo)


def newton(f, f_prima, x0, kmax=200, tol=1e-8,
           multiplicidad=1, imprimir=False):
    """Método de Newton; regresa (raíz, iteraciones) o (None, kmax)."""
    x_viejo = x0
    for k in range(1, kmax):
        x_nuevo = x_viejo - multiplicidad * f(x_viejo) / f_prima(x_viejo)
        if imprimir:
            print(f"{k:3d} {x_nuevo!s:>20} {x_nuevo - x_viejo!s:>20} "
                  f"{abs(f(x_nuevo)):12.4e}")
        if abs(x_nuevo - x_viejo) <= tol * max(1.0, abs(x_nuevo)):
            return x_nuevo, k
        x_viejo = x_nuevo
    return None, kmax


def ridders(f, x0, x1, kmax=200, tol=1e-8, imprimir=False):
    """Método de Ridders en intervalo con cambio de signo."""
    f0, f1 = f(x0), f(x1)
    if f0 * f1 > 0:
        raise ValueError(f"f({x0}) y f({x1}) tienen el mismo signo: "
                         "el intervalo no encierra una raíz")
    if f0 == 0:
        return x0, 0
    if f1 == 0:
        return x1, 0

    anterior = None
    for k in range(1, kmax):
        xm = (x0 + x1) / 2.0
        fm = f(xm)
        if fm == 0:
            return xm, k
        radicando = fm * fm - f0 * f1
        if radicando <= 0:
            # Redondeo puede llevar un radicando diminuto bajo cero.
            if radicando > -1e-30:
                radicando = 0.0
            if radicando == 0.0:
                return xm, k
            raise ArithmeticError("radicando negativo en Ridders")
        signo = 1.0 if f0 > 0 else -1.0
        x3 = xm + signo * fm * (xm - x0) / raiz_cuadrada(radicando)
        f3 = f(x3)
        if f3 == 0:
            return x3, k
        if imprimir:
            cambio = abs(x3 - anterior) if anterior is not None else abs(x3 - xm)
            print(f"{k:3d} {x3:20.16f} {cambio:12.4e} {abs(f3):12.4e}")
        if anterior is not None and abs(x3 - anterior) <= tol * max(1.0, abs(x3)):
            return x3, k
        if fm * f3 < 0:
            x0, f0, x1, f1 = xm, fm, x3, f3
        elif f0 * f3 < 0:
            x1, f1 = x3, f3
        else:
            x0, f0 = x3, f3
        anterior = x3
    return None, kmax


def secante(f, x0, x1, kmax=200, tol=1e-8, imprimir=False):
    """Encuentra una raíz con el método de la secante.

    Regresa (raíz, iteraciones), o (None, kmax) si no converge.
    """
    f0 = f(x0)
    for k in range(1, kmax):
        f1 = f(x1)
        if f1 == f0:
            raise ZeroDivisionError("la secante tiene pendiente cero")
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        if imprimir:
            print(f"{k:3d} {x2:20.16g} {abs(x2-x1):12.4e} {abs(f(x2)):12.4e}")
        if abs(x2 - x1) <= tol * max(1.0, abs(x2)):
            return x2, k
        x0, x1, f0 = x1, x2, f1
    return None, kmax
