"""Integración numérica aplicada a tres problemas de física."""

# Permite ejecutar este archivo y las pruebas desde cualquier carpeta del repo.
from pathlib import Path
import sys

_RAIZ_PROYECTO = Path(__file__).resolve().parents[2]
if str(_RAIZ_PROYECTO) not in sys.path:
    sys.path.insert(0, str(_RAIZ_PROYECTO))

from fiscomp.funciones_especiales import (
    PI, coseno, exponencial, ln, raiz_cuadrada, seno,
)
from fiscomp.integrales import (
    adaptativa, gauss_legendre, gauss_legendre_parametros, trapecio,
)


# Ejercicio 1a: regla compuesta del punto medio.
def punto_medio(f, a, b, n):
    """Regla compuesta del punto medio con n puntos de malla."""
    if n < 2:
        raise ValueError("la regla del punto medio necesita n >= 2 puntos")
    h = (b - a) / (n - 1)
    return h * sum(f(a + (i + 0.5) * h) for i in range(n - 1))


# Ejercicio 1b: trapecio adaptativo sin repetir evaluaciones.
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


# Ejercicio 1c: período del péndulo mediante K(A).
def periodo_pendulo(theta0, n=20):
    """Cociente T/T0 usando la integral elíptica completa K(A)."""
    A = seno(theta0 / 2.0)
    K = gauss_legendre(
        lambda phi: 1.0 / raiz_cuadrada(1.0 - A*A*seno(phi)**2),
        0.0, PI/2.0, n,
    )
    return 2.0 * K / PI


# Ejercicio 1d: período con la integral original y punto medio.
def periodo_directo(theta0, n):
    """Cociente T/T0 integrando directamente en theta con punto medio."""
    c0 = coseno(theta0)
    integral = punto_medio(
        lambda theta: 1.0 / raiz_cuadrada(coseno(theta) - c0),
        0.0, theta0, n,
    )
    return raiz_cuadrada(2.0) * integral / PI


# Ejercicio 2a: integrando de Debye en forma estable.
def integrando_debye(x):
    """Forma estable de x^4 exp(x)/(exp(x)-1)^2 para x >= 0."""
    if x == 0.0:
        return 0.0
    emx = exponencial(-x)
    return x**4 * emx / (1.0 - emx)**2


# Ejercicio 2b: integral de Debye hasta infinito con cambio de variable.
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


# Ejercicio 2c: capacidad calorífica para t=T/Theta_D.
def capacidad_debye(t, n=40):
    """C_V/(3Nk_B) para t=T/Theta_D."""
    return 3.0*t**3*gauss_legendre(integrando_debye, 0.0, 1.0/t, n)


# Ejercicio 2a: comparar la fórmula directa con la forma estable.
def _tabla_debye_2a():
    print("\n--- 2a. Integrando de Debye: fórmula directa y forma estable ---")
    print(f"{'x':>12} {'fórmula directa':>24} {'forma estable':>20}")
    for x in (0.0, 1e-8, 800.0):
        try:
            e = exponencial(x)
            directo = x**4 * e / (e - 1.0)**2
            directo_txt = f"{directo:.8g}"
        except (ZeroDivisionError, OverflowError) as exc:
            directo_txt = type(exc).__name__
        print(f"{x:12.4g} {directo_txt:>24} {integrando_debye(x):20.8g}")


# Ejercicio 3a: cuadratura de Gauss-Legendre bidimensional.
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


# Ejercicio 3a: potencial de la placa para z distinto de cero.
def potencial_placa(z, n=20):
    """V(z)/(k sigma) para la placa cuadrada [-1,1] x [-1,1]."""
    return gauss_legendre_2d(
        lambda x, y: 1.0/raiz_cuadrada(x*x + y*y + z*z),
        -1.0, 1.0, -1.0, 1.0, n,
    )


# Ejercicio 3c: potencial central en coordenadas polares.
def potencial_placa_centro(n):
    """Potencial en el centro calculado en coordenadas polares."""
    return 8.0 * gauss_legendre(
        lambda theta: gauss_legendre(
            lambda r: 1.0, 0.0, 1.0/coseno(theta), n,
        ), 0.0, PI/4.0, n,
    )


# Auxiliar del ejercicio 1b: contar llamadas a la función integrando.
class ContarEvaluaciones:
    """Envuelve una función y cuenta cuántas veces se evalúa."""
    def __init__(self, funcion):
        self.funcion = funcion
        self.evaluaciones = 0

    def __call__(self, x):
        self.evaluaciones += 1
        return self.funcion(x)


# Ejercicio 1a: tabla de errores de punto medio y trapecio.
def _tabla_punto_medio():
    print("\n--- 1a. Punto medio y trapecio: potencial de la varilla ---")
    exacto = ln(1.0 + raiz_cuadrada(2.0))
    f = lambda x: 1.0/raiz_cuadrada(x*x + 1.0)
    print(f"{'n':>7} {'error punto medio':>20} {'error trapecio':>18} {'cociente':>12}")
    for n in (11, 51, 101):
        em = abs(punto_medio(f, 0.0, 1.0, n) - exacto)
        et = abs(trapecio(f, 0.0, 1.0, n) - exacto)
        print(f"{n:7d} {em:20.6e} {et:18.6e} {et/em:12.6f}")


# Ejercicio 1b: tabla de evaluaciones de los dos trapecios adaptativos.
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


# Ejercicios 1c y 1d: tablas del período y su convergencia.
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


# Ejercicios 2b y 2c: tablas de integrales y capacidad de Debye.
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


# Ejercicio 3b y 3c: expansión lejana y comparación en el centro.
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


# Ejercicio 3a: ejemplo de la integral 2D y del potencial de la placa.
def _tabla_placa_3a():
    print("\n--- 3a. Cuadratura 2D y potencial de la placa ---")
    ejemplo = gauss_legendre_2d(lambda x, y: x*y, 0.0, 1.0, 0.0, 1.0, 4)
    print(f"Integral de x*y en [0,1]x[0,1]: {ejemplo:.12g} (exacta: 0.25)")
    print(f"Potencial de la placa en z=1: {potencial_placa(1.0, 20):.12g}")


if __name__ == "__main__":
    # Ejercicio 1a: punto medio y trapecio.
    _tabla_punto_medio()
    # Ejercicio 1b: integración adaptativa y conteo de evaluaciones.
    _tabla_adaptativa()
    # Ejercicios 1c y 1d: período del péndulo y convergencia directa.
    _tabla_pendulo()
    # Ejercicio 2a: comportamiento numérico del integrando de Debye.
    _tabla_debye_2a()
    # Ejercicios 2b y 2c: integral infinita y capacidad calorífica.
    _tabla_debye()
    # Ejercicio 3a: cuadratura 2D y potencial para z distinto de cero.
    _tabla_placa_3a()
    # Ejercicios 3b y 3c: límite lejano y potencial en el centro.
    _tabla_placa()


# Respuestas a las preguntas
#
# Ejercicio 1 — El período del péndulo
# 1. Para n suficientemente grande, el cociente entre el error del
#    trapecio y el del punto medio es aproximadamente 2. Ambos errores
#    son de orden h^2: si D=f'(b)-f'(a), el error del trapecio es
#    aproximadamente h^2 D/12 y el del punto medio es -h^2 D/24.
#    Al combinarlos como (2*M + T)/3 se cancela el
#    término proporcional a h^2; el resultado es la regla de Simpson,
#    cuyo error dominante es de orden h^4.
# 2. El método incremental ahorra aproximadamente n evaluaciones cuando
#    n es grande: el método adaptativo ordinario vuelve a evaluar los
#    nodos de mallas anteriores, mientras que el incremental evalúa cada
#    nodo necesario una sola vez y termina con exactamente n llamadas.
#    Para K(sin 30°), el integrando es suave y simétrico en [0, pi/2]. Su
#    extensión periódica también es suave; por eso la regla del trapecio
#    converge muy rápido y requiere pocos puntos.
# 3. Según la tabla, la aproximación de amplitud pequeña tiene error
#    inferior al 1 % a 90° y superior al 1 % a 120°; el límite está cerca
#    de 105°. Cuando theta0 se acerca a 180°, el período crece sin límite
#    (diverge logarítmicamente), porque el péndulo se aproxima a la
#    posición inestable superior y tarda cada vez más en pasar por ella.
#    En 179° el integrando de K presenta un pico muy estrecho cerca de
#    phi=pi/2; las reglas de Gauss con 10 o 40 puntos no lo muestrean con
#    suficiente resolución y sus resultados difieren.
# 4. No se debe aplicar trapecio directamente porque el integrando de la
#    fórmula original diverge en theta=theta0; evaluarlo en ese extremo
#    produce un valor infinito. El punto medio evita evaluar el extremo,
#    pero su error es de orden h^(1/2), ya que la singularidad se comporta
#    como (theta0-theta)^(-1/2). El cambio de variable convierte la
#    integral en K(A), cuyo integrando es finito para A<1, y elimina esa
#    singularidad del intervalo de integración.
#
# Ejercicio 2 — La capacidad calorífica de Debye
# 1. La fórmula directa produce 0/0 en x=0 y, para x grande, exp(x) puede
#    desbordar la capacidad de un float. Multiplicando numerador y
#    denominador por exp(-2x), se obtiene x^4 exp(-x)/(1-exp(-x))^2,
#    que evita calcular exp(x). En x=0 se define el valor por continuidad:
#    como exp(x)-1 es aproximadamente x, el integrando se comporta como
#    x^2 y su límite es 0.
# 2. Cuando t tiende a infinito (temperatura alta), el límite 1/t tiende
#    a cero. Como el integrando de Debye se comporta como x^2 cerca de
#    cero, la integral es aproximadamente (1/t)^3/3; al multiplicarla
#    por 3t^3 se obtiene C_V/(3Nk_B) -> 1. La ley de bajas temperaturas
#    tiene error menor al 1 % hasta aproximadamente t=0.09. Para t pequeño,
#    sustituir 1/t por infinito agrega la cola 3t^3 integral_(1/t)^infinito
#    f(x)dx. Como f(x) se comporta como x^4 exp(-x) para x grande, esa
#    corrección es aproximadamente 3t^3 exp(-1/t) por un polinomio en
#    1/t, y resulta exponencialmente pequeña.
# 3. Con n=20 en [0,100], los nodos de Gauss se reparten por todo el
#    intervalo largo; quedan pocos en la zona de x del orden de 1 a unos
#    pocos, que es donde se concentra casi toda la integral. En el cambio
#    u=1/(1+x), la integral infinita se transforma al intervalo [0,1] y
#    los nodos se distribuyen de manera más apropiada para esa zona y su
#    cola. Por eso integral_debye_infinita suele ser más precisa con los
#    mismos n puntos cuando t=0.01.
#
# Ejercicio 3 — El potencial de una placa cargada
# 1. Para z mucho mayor que las dimensiones de la placa, se expande
#    1/sqrt(x^2+y^2+z^2) = 1/z - (x^2+y^2)/(2z^3) + ... . Al integrar
#    sobre [-1,1]x[-1,1], el primer término da 4/z y el siguiente da
#    C/z^3, con C=-1/2 integral integral (x^2+y^2) dxdy = -4/3.
#    Para z muy grande, V y 4/z son casi iguales; al restarlos se pierden
#    cifras significativas por cancelación numérica, aunque cada valor
#    se haya calculado con buena precisión.
# 2. Si n es impar, la cuadratura de Gauss incluye el nodo x=0 en cada
#    dimensión. El par de nodos (0,0) hace que el integrando en z=0
#    requiera dividir entre cero. Si n es par, ninguno de los nodos es
#    cero y la suma puede calcularse, aunque aproxima una integral con
#    singularidad y converge lentamente. En coordenadas cartesianas el
#    error disminuye aproximadamente como 1/n, no con la rapidez que se
#    observa para integrandos suaves.
# 3. En coordenadas polares, el elemento de área es r dr dtheta y el
#    integrando 1/r; el factor r del jacobiano cancela la singularidad.
#    La integral radial queda integral_0^(1/cos(theta)) dr = sec(theta).
#    Por simetría, el potencial total es 8 integral_0^(pi/4) sec(theta)
#    dtheta. Una primitiva es ln(sec(theta)+tan(theta)); al evaluar los
#    extremos se obtiene 8 ln(1+sqrt(2)).
