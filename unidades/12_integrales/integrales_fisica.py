"""Integración numérica aplicada a tres problemas de física."""

from fiscomp.funciones_especiales import (
    PI, coseno, exponencial, ln, raiz_cuadrada, seno,
)
from fiscomp.integrales import (
    adaptativa, gauss_legendre, gauss_legendre_parametros, trapecio,
)


def punto_medio(f, a, b, n):
    """Regla compuesta del punto medio con n puntos de malla."""
    if n < 2:
        raise ValueError("la regla del punto medio necesita n >= 2 puntos")
    h = (b - a) / (n - 1)
    return h * sum(f(a + (i + 0.5) * h) for i in range(n - 1))


def trapecio_adaptativo(f, a, b, kmax=20, tol=1e-12):
    """Trapecio adaptativo que evalúa solo nodos nuevos en cada refinamiento."""
    n = 3
    valor = trapecio(f, a, b, n)
    for _ in range(kmax):
        n_nuevo = 2 * n - 1
        h_nuevo = (b - a) / (n_nuevo - 1)
        suma = sum(f(a + i*h_nuevo) for i in range(1, n_nuevo - 1, 2))
        valor_nuevo = 0.5 * valor + h_nuevo * suma
        error = abs(valor_nuevo - valor) / (3.0 * abs(valor_nuevo))
        if error < tol:
            return valor_nuevo, n_nuevo
        n, valor = n_nuevo, valor_nuevo
    return None, n


def periodo_pendulo(theta0, n=20):
    """Cociente T/T0 usando la integral elíptica completa K(A)."""
    A = seno(theta0 / 2.0)
    K = gauss_legendre(
        lambda phi: 1.0 / raiz_cuadrada(1.0 - A*A*seno(phi)**2),
        0.0, PI/2.0, n,
    )
    return 2.0 * K / PI


def periodo_directo(theta0, n):
    """Cociente T/T0 integrando directamente en theta con punto medio."""
    c0 = coseno(theta0)
    integral = punto_medio(
        lambda theta: 1.0 / raiz_cuadrada(coseno(theta) - c0),
        0.0, theta0, n,
    )
    return raiz_cuadrada(2.0) * integral / PI


def integrando_debye(x):
    """Forma estable de x^4 exp(x)/(exp(x)-1)^2 para x >= 0."""
    if x == 0.0:
        return 0.0
    emx = exponencial(-x)
    return x**4 * emx / (1.0 - emx)**2


def integral_debye_infinita(n):
    """Integral de Debye hasta infinito con el cambio u=1/(1+x)."""
    def transformado(u):
        if u <= 0.0:
            return 0.0
        x = (1.0 - u) / u
        if x > 700.0:
            return 0.0
        return integrando_debye(x) / u**2
    return gauss_legendre(transformado, 0.0, 1.0, n)


def capacidad_debye(t, n=40):
    """C_V/(3Nk_B) para t=T/Theta_D."""
    return 3.0*t**3*gauss_legendre(integrando_debye, 0.0, 1.0/t, n)


def gauss_legendre_2d(f, a, b, c, d, n):
    """Cuadratura tensorial de Gauss-Legendre en [a,b] x [c,d]."""
    nodos, pesos = gauss_legendre_parametros(n)
    xc, hx = (a+b)/2.0, (b-a)/2.0
    yc, hy = (c+d)/2.0, (d-c)/2.0
    suma = 0.0
    for xi, wi in zip(nodos, pesos):
        x = xc + hx*xi
        for yj, wj in zip(nodos, pesos):
            suma += wi*wj*f(x, yc + hy*yj)
    return hx*hy*suma


def potencial_placa(z, n=20):
    """V(z)/(k sigma) para la placa cuadrada [-1,1] x [-1,1]."""
    return gauss_legendre_2d(
        lambda x, y: 1.0/raiz_cuadrada(x*x + y*y + z*z),
        -1.0, 1.0, -1.0, 1.0, n,
    )


def potencial_placa_centro(n):
    """Potencial en el centro calculado en coordenadas polares."""
    return 8.0 * gauss_legendre(
        lambda theta: gauss_legendre(
            lambda r: 1.0, 0.0, 1.0/coseno(theta), n,
        ), 0.0, PI/4.0, n,
    )


class ContarEvaluaciones:
    """Envuelve una función y cuenta cuántas veces se evalúa."""
    def __init__(self, funcion):
        self.funcion = funcion
        self.evaluaciones = 0

    def __call__(self, x):
        self.evaluaciones += 1
        return self.funcion(x)


def _tabla_punto_medio():
    print("\n--- 1a. Punto medio y trapecio: potencial de la varilla ---")
    exacto = ln(1.0 + raiz_cuadrada(2.0))
    f = lambda x: 1.0/raiz_cuadrada(x*x + 1.0)
    print(f"{'n':>7} {'error punto medio':>20} {'error trapecio':>18} {'cociente':>12}")
    for n in (11, 51, 101):
        em = abs(punto_medio(f, 0.0, 1.0, n) - exacto)
        et = abs(trapecio(f, 0.0, 1.0, n) - exacto)
        print(f"{n:7d} {em:20.6e} {et:18.6e} {et/em:12.6f}")


def _tabla_adaptativa():
    print("\n--- 1b. Trapecio adaptativo: evaluaciones ---")
    A = seno(PI/6.0)
    casos = (
        ("varilla", lambda x: 1.0/raiz_cuadrada(x*x+1.0), 1.0, 1e-12),
        ("K(sin 30°)", lambda p: 1.0/raiz_cuadrada(1.0-A*A*seno(p)**2),
         PI/2.0, 1e-12),
    )
    for nombre, f, b, tol in casos:
        c1 = ContarEvaluaciones(f)
        v1, n1 = adaptativa(c1, 0.0, b, trapecio, tol=tol)
        c2 = ContarEvaluaciones(f)
        v2, n2 = trapecio_adaptativo(c2, 0.0, b, tol=tol)
        print(f"{nombre}: adaptativa=({v1:.15g}, n={n1}, eval={c1.evaluaciones}); "
              f"incremental=({v2:.15g}, n={n2}, eval={c2.evaluaciones})")


def _tabla_pendulo():
    print("\n--- 1c. Período del péndulo, T/T0 ---")
    print(f"{'theta0':>8} {'n=10':>16} {'n=40':>16} {'aprox. pequeña':>18}")
    for grados in (10, 30, 60, 90, 120, 150, 170, 179):
        theta = grados*PI/180.0
        aproximacion = 1 + theta**2/16 + 11*theta**4/3072
        print(f"{grados:7d}° {periodo_pendulo(theta,10):16.10f} "
              f"{periodo_pendulo(theta,40):16.10f} {aproximacion:18.10f}")
    print("\n--- 1d. Integral directa a 60 grados ---")
    theta, referencia = PI/3.0, periodo_pendulo(PI/3.0, 40)
    print(f"{'n':>8} {'error absoluto':>18} {'orden estimado':>18}")
    previo, n_previo = None, None
    for n in (11, 101, 1001, 10001, 100001):
        error = referencia - periodo_directo(theta, n)
        orden = "-" if previo is None else f"{ln(previo/error)/ln((n-1)/(n_previo-1)):.5f}"
        print(f"{n:8d} {error:18.8e} {orden:>18}")
        previo, n_previo = error, n


def _tabla_debye():
    exacta = 4.0*PI**4/15.0
    print("\n--- 2b. Integral de Debye hasta infinito ---")
    for n in (10, 20, 40, 80):
        valor = integral_debye_infinita(n)
        print(f"n={n:2d}: integral={valor:.14g}, error={abs(valor-exacta):.3e}")
    print("\n--- 2c. Capacidad calorífica de Debye ---")
    print(f"{'t':>7} {'n=20':>15} {'n=80':>15} {'ley t^3':>15}")
    for t in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 3):
        ley = 4.0*PI**4/5.0*t**3
        print(f"{t:7.2g} {capacidad_debye(t,20):15.9g} "
              f"{capacidad_debye(t,80):15.9g} {ley:15.9g}")
    print("t=0.01 con integral infinita:",
          3.0*1e-6*integral_debye_infinita(80))


def _tabla_placa():
    print("\n--- 3b. Potencial de la placa ---")
    print(f"{'z':>10} {'V(z)':>18} {'4/z':>18} {'z^3(V-4/z)':>18}")
    for z in (0.1, 0.5, 1, 2, 5, 10, 100, 1e4, 1e5, 1e6):
        V = potencial_placa(z, 40)
        print(f"{z:10.3g} {V:18.10g} {4/z:18.10g} {z**3*(V-4/z):18.10g}")
    print("\n--- 3c. Potencial en el centro ---")
    exacto = 8.0*ln(1.0 + raiz_cuadrada(2.0))
    for n in (4, 5, 8, 16, 32, 64):
        try:
            V = potencial_placa(0.0, n)
            print(f"n={n:2d}: cartesiano={V:.12g}, error={abs(V-exacto):.3e}")
        except ZeroDivisionError:
            print(f"n={n:2d}: cartesiano singular (incluye el nodo central)")
        polar = potencial_placa_centro(n)
        print(f"       polar={polar:.12g}, error={abs(polar-exacto):.3e}")


if __name__ == "__main__":
    _tabla_punto_medio()
    _tabla_adaptativa()
    _tabla_pendulo()
    print("\nDebye en x=0, 1e-8, 800:", integrando_debye(0.0),
          integrando_debye(1e-8), integrando_debye(800.0))
    _tabla_debye()
    _tabla_placa()


# Respuestas 
#
# Ejercicio 1:
# 1. Ambos errores son O(h^2), pero sus constantes tienen signo opuesto;
#    para esta función el error del trapecio tiene magnitud aproximadamente
#    doble. La combinación (2*M + T)/3 cancela el término h^2 y da Simpson.
# 2. La fórmula incremental evalúa f exactamente n veces; adaptativa vuelve
#    a calcular nodos viejos. Para K, la extensión periódica del integrando
#    es suave y el trapecio converge muy rápido en funciones periódicas.
# 3. La aproximación de amplitud pequeña se mantiene dentro de 1% hasta
#    alrededor de 105 grados (90 grados sí cumple y 120 no). Cuando theta0 tiende a pi, T diverge
#    logarítmicamente. Cerca de 179 grados el pico de K es estrecho y n=10
#    o 40 no lo resuelven bien.
# 4. La integral directa tiene una singularidad integrable proporcional a
#    (theta0-theta)^(-1/2), así que el trapecio evalúa infinito en el extremo.
#    Punto medio evita el extremo pero converge como h^(1/2). El cambio dado
#    transforma la integral en K(A), sin esa singularidad.
#
# Ejercicio 2:
# 1. La fórmula original da 0/0 en cero y exp(x) puede desbordarse. Al
#    multiplicar por exp(-2x) queda x^4 exp(-x)/(1-exp(-x))^2; el límite en
#    cero es 0, pues el integrando se comporta como x^2.
# 2. A temperatura alta C_V/(3Nk_B) tiende a 1. La ley t^3 tiene error
#    menor a 1% hasta t aproximadamente 0.09; sustituir 1/t por infinito
#    introduce una cola del orden de t^3 exp(-1/t) por un polinomio en 1/t.
# 3. En [0,100] los nodos de Gauss son escasos cerca de x de orden unos
#    pocos, donde se concentra la integral. El cambio u=1/(1+x) distribuye
#    mejor la cuadratura y permite incluir la cola infinita.
#
# Ejercicio 3:
# 1. Expandir da V=4/z - (1/(2z^3))*integral(x^2+y^2) dxdy + ...;
#    esa integral vale 8/3, así que C=-4/3. Para z grande, V y 4/z casi
#    coinciden y su resta pierde cifras significativas.
# 2. Con n impar el nodo (0,0) aparece y causa división entre cero; con n
#    par no cae exactamente allí. En cartesiano la convergencia es lenta
#    debido a la singularidad integrable.
# 3. En polares el jacobiano r cancela el factor 1/r. Queda
#    8*integral_0^(pi/4) sec(theta)dtheta = 8 ln(1+sqrt(2)).
