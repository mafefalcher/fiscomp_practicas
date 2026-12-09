"""Aplicaciones de métodos para EDOs a sistemas físicos.

Cada sección y cada tabla está marcada con el ejercicio e inciso
correspondiente. Las respuestas a las preguntas se imprimen al ejecutar
el archivo y también quedan como comentarios al final.
"""

# Permite ejecutar este archivo desde cualquier carpeta del repositorio.
from pathlib import Path
import sys

_RAIZ_PROYECTO = Path(__file__).resolve().parents[2]
if str(_RAIZ_PROYECTO) not in sys.path:
    sys.path.insert(0, str(_RAIZ_PROYECTO))

from math import ceil

from fiscomp.algebra_lineal import metodo_qr
from fiscomp.edos import euler, euler_implicito, resolver_edo, rk4
from fiscomp.funciones_especiales import (
    PI, coseno, exponencial, ln, raiz_cuadrada, seno,
)
from fiscomp.matrices import Matrix
from fiscomp.raices import secante
from fiscomp.vectores import VectorND


# Herramienta común — periodo de una oscilación
def periodo(ts, xs, nivel=0.0):
    """Promedio entre cruces consecutivos hacia arriba del nivel indicado."""
    if len(ts) != len(xs) or len(ts) < 2:
        raise ValueError("ts y xs deben tener igual longitud y al menos dos puntos")
    cruces = []
    for j in range(len(xs) - 1):
        if xs[j] < nivel <= xs[j + 1]:
            fraccion = (nivel - xs[j]) / (xs[j + 1] - xs[j])
            cruces.append(ts[j] + fraccion * (ts[j + 1] - ts[j]))
    if len(cruces) < 2:
        raise ValueError("se necesitan al menos dos cruces hacia arriba para medir el período")
    return (cruces[-1] - cruces[0]) / (len(cruces) - 1)


# Ejercicio 1a — oscilador armónico libre
def f_oscilador(t, y, omega):
    """Lado derecho para y=(x,v): x'=v, v'=-omega^2*x."""
    x, v = y[0], y[1]
    return VectorND([v, -omega**2 * x])


def energia_oscilador(y, omega):
    """Energía por unidad de masa, E=(v^2+omega^2*x^2)/2."""
    x, v = y[0], y[1]
    return (v**2 + omega**2 * x**2) / 2.0


# Ejercicio 1b — oscilador amortiguado y forzado
def f_amortiguado(t, y, omega0, gamma, F0=0.0, omega=1.0):
    """Lado derecho para x''+gamma*x'+omega0^2*x=F0*cos(omega*t)."""
    x, v = y[0], y[1]
    aceleracion = -gamma * v - omega0**2 * x + F0 * coseno(omega * t)
    return VectorND([v, aceleracion])


def x_amortiguado_exacto(t, x0, v0, omega0, gamma):
    """Solución exacta del oscilador libre amortiguado en los tres regímenes."""
    discriminante = omega0**2 - gamma**2 / 4.0
    if discriminante > 0.0:
        wd = raiz_cuadrada(discriminante)
        B = (v0 + gamma * x0 / 2.0) / wd
        return exponencial(-gamma * t / 2.0) * (
            x0 * coseno(wd * t) + B * seno(wd * t)
        )
    if gamma == 2.0 * omega0:
        C = v0 + gamma * x0 / 2.0
        return exponencial(-gamma * t / 2.0) * (x0 + C * t)
    raiz = raiz_cuadrada(gamma**2 / 4.0 - omega0**2)
    r1, r2 = -gamma / 2.0 + raiz, -gamma / 2.0 - raiz
    c1 = (v0 - r2 * x0) / (r1 - r2)
    c2 = (r1 * x0 - v0) / (r1 - r2)
    return c1 * exponencial(r1 * t) + c2 * exponencial(r2 * t)


def amplitud_teorica(omega0, gamma, F0, omega):
    """Amplitud estacionaria teórica del oscilador forzado."""
    denominador = raiz_cuadrada((omega0**2 - omega**2)**2 + gamma**2 * omega**2)
    return F0 / denominador


def amplitud_estacionaria(omega0, gamma, F0, omega, pasos_por_periodo=100):
    """Mide el máximo |x| durante el último período después del transitorio."""
    if gamma <= 0.0 or omega <= 0.0 or pasos_por_periodo < 2:
        raise ValueError("gamma y omega deben ser positivos y se requieren al menos 2 pasos por período")
    transitorio = 2.0 * ln(1e6) / gamma
    periodo_fuerza = 2.0 * PI / omega
    M = ceil(transitorio / periodo_fuerza)
    periodos = M + 1
    n = periodos * pasos_por_periodo + 1
    t_final = periodos * periodo_fuerza
    f = lambda t, y: f_amortiguado(t, y, omega0, gamma, F0, omega)
    _, ys = rk4(f, 0.0, t_final, n, VectorND([0.0, 0.0]))
    ultimo_periodo = ys[-(pasos_por_periodo + 1):]
    return max(abs(y[0]) for y in ultimo_periodo)


# Ejercicio 1c — dos osciladores acoplados
def f_acoplados(t, y, omega0, kappa):
    """Lado derecho para y=(x1,x2,v1,v2) de dos osciladores acoplados."""
    x1, x2, v1, v2 = y[0], y[1], y[2], y[3]
    a1 = -omega0**2 * x1 - kappa * (x1 - x2)
    a2 = -omega0**2 * x2 - kappa * (x2 - x1)
    return VectorND([v1, v2, a1, a2])


# Ejercicio 2 — péndulo no lineal
def f_pendulo(t, y):
    """Lado derecho para y=(theta,omega): theta'=omega, omega'=-sin(theta)."""
    theta, omega = y[0], y[1]
    return VectorND([omega, -seno(theta)])


def energia_pendulo(y):
    """Energía por unidad de mL^2: omega^2/2+1-cos(theta)."""
    theta, omega = y[0], y[1]
    return omega**2 / 2.0 + 1.0 - coseno(theta)


# Ejercicio 2a — método simpléctico de Verlet de velocidades
def paso_verlet(f, t, y, h):
    """Un paso de Verlet para y=(x,v) y aceleración independiente de v."""
    x, v = y[0], y[1]
    aceleracion = f(t, y)[1]
    x_nuevo = x + h * v + h**2 * aceleracion / 2.0
    aceleracion_nueva = f(t + h, VectorND([x_nuevo, v]))[1]
    v_nuevo = v + h * (aceleracion + aceleracion_nueva) / 2.0
    return VectorND([x_nuevo, v_nuevo])


# Ejercicio 2b — período numérico del péndulo
def periodo_numerico(theta0, h=0.01):
    """Calcula T/(2*pi) con RK4 y los cruces ascendentes de theta=0."""
    n = round(20.0 * PI / h) + 1
    t_final = 20.0 * PI
    ts, ys = rk4(f_pendulo, 0.0, t_final, n, VectorND([theta0, 0.0]))
    return periodo(ts, [y[0] for y in ys]) / (2.0 * PI)


# Ejercicio 3 — modelo de Lotka–Volterra
def f_lotka_volterra(t, y, alfa, beta, gamma, delta):
    """Lado derecho para el vector poblacional y=(presas,depredadores)."""
    presas, depredadores = y[0], y[1]
    return VectorND([
        alfa * presas - beta * presas * depredadores,
        delta * presas * depredadores - gamma * depredadores,
    ])


def cantidad_conservada(y, alfa, beta, gamma, delta):
    """Invariante de Lotka–Volterra; requiere poblaciones positivas."""
    presas, depredadores = y[0], y[1]
    return (delta * presas - gamma * ln(presas)
            + beta * depredadores - alfa * ln(depredadores))


# Ejercicio 4 (opcional) — trapecio implícito para una ecuación escalar
def paso_trapecio_implicito(f, x, y, h):
    """Resuelve un paso del método del trapecio implícito con la secante."""
    x_nuevo = x + h
    fy = f(x, y)

    def residuo(z):
        return z - y - h * (fy + f(x_nuevo, z)) / 2.0

    z0 = y
    z1 = y + h * fy
    if z1 == z0:
        z1 = z0 + h
    if residuo(z1) == 0.0:
        return z1
    z, _ = secante(residuo, z0, z1, kmax=100, tol=1e-12)
    if z is None:
        raise ArithmeticError(f"el paso del trapecio implícito en x={x_nuevo} no convergió")
    return z


def trapecio_implicito(f, a, b, n, y0):
    """Integra una EDO escalar con el método del trapecio implícito."""
    return resolver_edo(paso_trapecio_implicito, f, a, b, n, y0)


def _error_maximo_amortiguado(ts, ys, x0, v0, omega0, gamma):
    """Error máximo en x contra la solución exacta sin forzamiento."""
    return max(abs(y[0] - x_amortiguado_exacto(t, x0, v0, omega0, gamma))
               for t, y in zip(ts, ys))


# Salida del ejercicio 1a: errores, energía medida y factores teóricos.
def _tabla_oscilador_libre():
    print("\n--- Ejercicio 1a: oscilador armónico libre ---")
    omega, t_final, y0 = 2.0, 10.0 * PI, VectorND([1.0, 0.0])
    E0 = energia_oscilador(y0, omega)
    print(f"{'n':>6} {'error x Euler':>15} {'E/E0 Euler':>15} {'pred. Euler':>15} "
          f"{'error x RK4':>15} {'E/E0 RK4':>15} {'pred. RK4':>15}")
    for n in (101, 201, 401, 801, 1601, 3201):
        h = t_final / (n - 1)
        f = lambda t, y: f_oscilador(t, y, omega)
        ts_e, ys_e = euler(f, 0.0, t_final, n, y0)
        ts_r, ys_r = rk4(f, 0.0, t_final, n, y0)
        exacto_final = coseno(omega * t_final)
        err_e = abs(ys_e[-1][0] - exacto_final)
        err_r = abs(ys_r[-1][0] - exacto_final)
        ratio_e = energia_oscilador(ys_e[-1], omega) / E0
        ratio_r = energia_oscilador(ys_r[-1], omega) / E0
        factor_e = (1.0 + omega**2 * h**2)**(n - 1)
        factor_r = (1.0 - (omega*h)**6 / 72.0 + (omega*h)**8 / 576.0)**(n - 1)
        print(f"{n:6d} {err_e:15.5e} {ratio_e:15.6g} {factor_e:15.6g} "
              f"{err_r:15.5e} {ratio_r:15.12g} {factor_r:15.12g}")
    ts, ys = rk4(lambda t, y: f_oscilador(t, y, omega), 0.0,
                 t_final, 1601, y0)
    T = periodo(ts, [y[0] for y in ys])
    print(f"Período medido con RK4, n=1601: T={T:.12g}; exacto={2*PI/omega:.12g}")


# Salida del ejercicio 1b: solución exacta y curva de resonancia.
def _tabla_amortiguado():
    print("\n--- Ejercicio 1b: oscilador amortiguado sin forzamiento ---")
    omega0, x0, v0 = 1.0, 1.0, 0.0
    print(f"{'gamma':>8} {'error máximo RK4':>20}")
    for gamma in (0.5, 2.0, 5.0):
        f = lambda t, y: f_amortiguado(t, y, omega0, gamma)
        ts, ys = rk4(f, 0.0, 10.0, 1001, VectorND([x0, v0]))
        err = _error_maximo_amortiguado(ts, ys, x0, v0, omega0, gamma)
        print(f"{gamma:8.3f} {err:20.8e}")

    print("\n--- Ejercicio 1b: curvas de resonancia ---")
    print(f"{'gamma':>7} {'omega':>7} {'A numérica':>16} {'A teórica':>16}")
    omega0, F0 = 1.0, 1.0
    omegas = [0.50 + 0.05*j for j in range(21)]
    for gamma in (0.1, 0.5):
        for omega in omegas:
            An = amplitud_estacionaria(omega0, gamma, F0, omega)
            At = amplitud_teorica(omega0, gamma, F0, omega)
            print(f"{gamma:7.2f} {omega:7.2f} {An:16.8g} {At:16.8g}")
    print("\nAnchura de resonancia (amplitudes relativas al máximo teórico):")
    print(f"{'gamma':>8} {'A(w0-gamma/2)/Amax':>23} {'A(w0+gamma/2)/Amax':>23}")
    for gamma in (0.05, 0.1, 0.5):
        wr = raiz_cuadrada(omega0**2 - gamma**2 / 2.0)
        Amax = amplitud_teorica(omega0, gamma, F0, wr)
        inferior = amplitud_teorica(omega0, gamma, F0, omega0 - gamma/2.0) / Amax
        superior = amplitud_teorica(omega0, gamma, F0, omega0 + gamma/2.0) / Amax
        print(f"{gamma:8.3f} {inferior:23.10f} {superior:23.10f}")


# Salida del ejercicio 1c: modos, pulsaciones y matriz de eigenvalores.
def _tabla_acoplados():
    print("\n--- Ejercicio 1c: dos osciladores acoplados ---")
    omega0, kappa, h, t_final = 1.0, 0.05, 0.01, 100.0
    for nombre, condiciones in (
        ("en fase", VectorND([1.0, 1.0, 0.0, 0.0])),
        ("en contrafase", VectorND([1.0, -1.0, 0.0, 0.0])),
    ):
        ts, ys = rk4(lambda t, y: f_acoplados(t, y, omega0, kappa),
                     0.0, t_final, round(t_final/h)+1, condiciones)
        T = periodo(ts, [y[0] for y in ys])
        frecuencia = 2.0 * PI / T
        print(f"Modo {nombre}: T medido={T:.10g}, omega medida={frecuencia:.10g}")
    omega1 = omega0
    omega2 = raiz_cuadrada(omega0**2 + 2.0*kappa)

    print("\nPulsaciones: energía por masa cada 10 unidades de tiempo")
    ts, ys = rk4(lambda t, y: f_acoplados(t, y, omega0, kappa), 0.0, 140.0,
                 14001, VectorND([1.0, 0.0, 0.0, 0.0]))
    print(f"{'t':>7} {'E1':>14} {'E2':>14}")
    for j in range(0, len(ts), 1000):
        y = ys[j]
        E1 = (y[2]**2 + omega0**2 * y[0]**2) / 2.0
        E2 = (y[3]**2 + omega0**2 * y[1]**2) / 2.0
        print(f"{ts[j]:7.1f} {E1:14.7g} {E2:14.7g}")
    candidatos = [(t, (y[3]**2 + omega0**2*y[1]**2)/2.0)
                  for t, y in zip(ts, ys) if t <= 70.0]
    tmax, E2max = max(candidatos, key=lambda par: par[1])
    print(f"Máximo numérico de E2 en [0,70]: t={tmax:.6g}, E2={E2max:.8g}")
    print(f"Predicción de pulsación pi/(omega2-omega1)={PI/(omega2-omega1):.8g}")

    K = Matrix([[omega0**2 + kappa, -kappa],
                [-kappa, omega0**2 + kappa]])
    lambdas = sorted(metodo_qr(K, kmax=1000))
    frecuencias = [raiz_cuadrada(lam) for lam in lambdas]
    print("Frecuencias por QR, sqrt(eigenvalores de K):", frecuencias)
    print("Frecuencias exactas de los modos:", [omega1, omega2])


# Salida del ejercicio 2a: deriva de energía con Euler, RK4 y Verlet.
def _tabla_verlet_energia():
    print("\n--- Ejercicio 2a: conservación de energía del péndulo ---")
    y0 = VectorND([PI/3.0, 0.0])
    E0 = energia_pendulo(y0)
    metodos = (("Euler", euler), ("RK4", rk4))
    finales = (10.0, 100.0, 1000.0)
    print(f"{'método':>9} {'h':>6} {'t final':>9} {'(E-E0)/E0':>18}")
    for nombre, metodo in metodos:
        for h in (0.1, 0.05):
            t_final = 1000.0
            n = round(t_final/h) + 1
            ts, ys = metodo(f_pendulo, 0.0, t_final, n, y0)
            for t in finales:
                indice = round(t/h)
                cambio = (energia_pendulo(ys[indice]) - E0) / E0
                print(f"{nombre:>9} {h:6.2f} {t:9.1f} {cambio:18.8e}")
    for h in (0.1, 0.05):
        n = round(1000.0/h) + 1
        ts, ys = resolver_edo(paso_verlet, f_pendulo, 0.0, 1000.0, n, y0)
        cambios = [(energia_pendulo(y) - E0) / E0 for y in ys]
        print(f"{'Verlet':>9} {h:6.2f} {1000.0:9.1f} {cambios[-1]:18.8e}")
        if h == 0.1:
            print(f"Verlet h=0.1: mínimo relativo={min(cambios):.8e}, "
                  f"máximo relativo={max(cambios):.8e}")


# Salida del ejercicio 2b: período según la amplitud.
def _tabla_periodo_pendulo():
    print("\n--- Ejercicio 2b: período numérico del péndulo ---")
    referencia = {60: 1.0731820071493645, 150: 1.7622037295037567}
    print(f"{'theta0':>8} {'T/T0 numérico':>18} {'referencia práctica 6':>24}")
    for grados in (10, 60, 90, 120, 150, 170, 179):
        valor = periodo_numerico(grados * PI / 180.0)
        texto = f"{referencia[grados]:.10f}" if grados in referencia else "—"
        print(f"{grados:7d}° {valor:18.10f} {texto:>24}")


# Salida del ejercicio 3: invariancia, positividad y períodos.
def _tabla_lotka_volterra():
    print("\n--- Ejercicio 3: depredador y presa (Lotka–Volterra) ---")
    alfa, beta, gamma, delta = 1.0, 0.1, 1.5, 0.075
    y0 = VectorND([10.0, 5.0])
    V0 = cantidad_conservada(y0, alfa, beta, gamma, delta)
    casos = (("Euler", euler, 0.01), ("Euler", euler, 0.001),
             ("RK4", rk4, 0.1), ("RK4", rk4, 0.01))
    print(f"{'método':>8} {'h':>8} {'(V-V0)/V0':>16} {'mínimo x':>14} {'máximo x':>14}")
    for nombre, metodo, h in casos:
        n = round(50.0/h) + 1
        f = lambda t, y: f_lotka_volterra(t, y, alfa, beta, gamma, delta)
        _, ys = metodo(f, 0.0, 50.0, n, y0)
        valores_x = [y[0] for y in ys]
        rel = (cantidad_conservada(ys[-1], alfa, beta, gamma, delta) - V0) / V0
        print(f"{nombre:>8} {h:8.3g} {rel:16.7e} {min(valores_x):14.7g} {max(valores_x):14.7g}")

    print("\nEuler h=0.1: primer paso con alguna población no positiva")
    f = lambda t, y: f_lotka_volterra(t, y, alfa, beta, gamma, delta)
    ts, ys = euler(f, 0.0, 50.0, 501, y0)
    for t, y in zip(ts, ys):
        if y[0] <= 0.0 or y[1] <= 0.0:
            print(f"t={t:.6g}, presas={y[0]:.8g}, depredadores={y[1]:.8g}")
            break

    print("\nPeríodos de la presa al cruzar hacia arriba el equilibrio x*=20")
    T_pequeno = 2.0*PI / raiz_cuadrada(alfa*gamma)
    print(f"Período de oscilación pequeña: {T_pequeno:.10g}")
    print(f"{'(x0,y0)':>14} {'período RK4':>16}")
    for presas0, depredadores0 in ((20.5, 10), (22, 10), (15, 8), (10, 5), (5, 3)):
        y0_caso = VectorND([presas0, depredadores0])
        _, ys = rk4(f, 0.0, 60.0, 6001, y0_caso)
        try:
            T = periodo([0.01*j for j in range(len(ys))], [y[0] for y in ys], nivel=20.0)
            print(f"{str((presas0, depredadores0)):>14} {T:16.9g}")
        except ValueError:
            print(f"{str((presas0, depredadores0)):>14} {'sin 2 cruces':>16}")


# Salida del ejercicio 4 opcional: estabilidad y orden.
def _tabla_trapecio_implicito():
    print("\n--- Ejercicio 4 (opcional): trapecio implícito y rigidez ---")
    a, b, y0 = 0.0, 0.15, 0.0
    f = lambda x, y: 501.0*exponencial(x) - 500.0*y
    exacta = exponencial(b) - exponencial(-500.0*b)
    print(f"{'n':>6} {'h':>10} {'error trapecio':>17} {'orden':>9} "
          f"{'error Euler atrás':>20} {'error RK4':>17}")
    error_anterior = None
    for n in (11, 21, 41, 81, 161, 321):
        h = (b-a)/(n-1)
        _, yt = trapecio_implicito(f, a, b, n, y0)
        _, ye = euler_implicito(f, a, b, n, y0)
        _, yr = rk4(f, a, b, n, y0)
        et, ee, er = abs(yt[-1]-exacta), abs(ye[-1]-exacta), abs(yr[-1]-exacta)
        orden = "—" if error_anterior is None else f"{ln(error_anterior/et)/ln(2.0):.4f}"
        print(f"{n:6d} {h:10.6f} {et:17.7e} {orden:>9} {ee:20.7e} {er:17.7e}")
        error_anterior = et
    print("\nPrimeros seis puntos con n=11, junto a la solución exacta")
    _, yt = trapecio_implicito(f, a, b, 11, y0)
    _, ye = euler_implicito(f, a, b, 11, y0)
    print(f"{'x':>9} {'trapecio implícito':>22} {'Euler atrás':>18} {'exacta':>18}")
    for j in range(6):
        x = b*j/10.0
        exacta_x = exponencial(x) - exponencial(-500.0*x)
        print(f"{x:9.5f} {yt[j]:22.12g} {ye[j]:18.12g} {exacta_x:18.12g}")


def _imprimir_respuestas():
    """Imprime respuestas breves y formales a las preguntas de la práctica."""
    print("\n--- Respuestas a las preguntas ---")
    print("\nHerramienta común — período")
    print("Se localizan los cruces ascendentes mediante interpolación lineal. "
          "Promediar la separación entre el primer y el último cruce reduce "
          "el efecto del error de interpolación de un solo ciclo.")

    print("\nEjercicio 1 — Osciladores armónicos")
    print("1. Euler hacia adelante no es estable para ningún h>0 en el oscilador "
          "libre: u=omega*x+i*v satisface u'=i*omega*u, por lo que mu=i*omega "
          "y |1+mu*h|=sqrt(1+omega^2*h^2)>1. En la tabla, Euler aumenta la "
          "energía. RK4 la disminuye para estos pasos. Al reducir h a la mitad, "
          "la pérdida total de energía se reduce aproximadamente por un factor 32.")
    print("2. El error global de Euler es O(h) y el de RK4 es O(h^4). Euler "
          "tiene un error grande porque su energía crece en cada paso por el "
          "factor 1+omega^2*h^2. El error final de RK4 parece bajar más rápido "
          "porque t=10*pi contiene un número entero de períodos: el error de "
          "fase entra en cos(20*pi+delta)=cos(delta) aprox. 1-delta^2/2. El error "
          "restante se aproxima a (1-E_final/E0)/2, asociado al cambio de amplitud.")
    print("3. El máximo teórico ocurre en omega_r=sqrt(omega0^2-gamma^2/2) y "
          "vale F0/[gamma*sqrt(omega0^2-gamma^2/4)]. Al aumentar gamma, el "
          "pico baja y se ensancha. La malla de frecuencias tiene separación "
          "0.05, por lo que en general no contiene exactamente omega_r; además, "
          "la medida numérica conserva un pequeño error de integración.")
    print("4. La condición inicial (1,0) es la suma de los modos en fase y en "
          "contrafase: x1=(cos(omega1*t)+cos(omega2*t))/2 y "
          "x2=(cos(omega1*t)-cos(omega2*t))/2. La interferencia transfiere "
          "energía entre las masas y la energía de la segunda alcanza su máximo "
          "cerca de pi/(omega2-omega1). E1+E2 omite la energía del resorte de "
          "acoplamiento; la energía total conservada incluye kappa*(x1-x2)^2/2.")

    print("\nEjercicio 2 — Péndulo no lineal")
    print("1. La energía inicial a 60 grados es 0.5; la barrera para llegar a la "
          "posición superior es E=2. Cuando el error relativo de Euler supera "
          "3, la energía rebasa esa barrera y el péndulo empieza a dar vueltas. "
          "Por eso con cambios relativos de 10 o 100 la trayectoria ya no "
          "representa una oscilación física alrededor del punto inferior.")
    print("2. Euler acumula energía y su error crece hasta alterar cualitativamente "
          "el movimiento. RK4 tiene un error pequeño a tiempos moderados, pero "
          "no garantiza energía acotada a tiempos arbitrariamente largos. Verlet "
          "es simpléctico y mantiene un error de energía acotado y oscilatorio, "
          "de orden O(h^2); Euler y RK4 tienen error global de estado O(h) y "
          "O(h^4), respectivamente, mientras su deriva de energía puede crecer "
          "con el tiempo. A t=10^5 se espera que Verlet conserve mejor la física.")
    print("3. Al acercarse theta0 a 180 grados, el período diverge y el integrando "
          "del período concentra su contribución cerca de la posición superior. "
          "Con duración fija 20*pi hay pocos ciclos completos y el error numérico "
          "de período es mayor; por eso 179 grados coincide peor con la integral.")
    print("4. Verlet requiere una aceleración que dependa de tiempo y posición, "
          "pero no de velocidad. El amortiguamiento incluye el término -gamma*v, "
          "así que esa hipótesis no se cumple.")

    print("\nEjercicio 3 — Depredador y presa")
    print("1. Euler produce órbitas que se abren hacia afuera. La cantidad V "
          "aumenta y el mínimo y máximo de presas se separan gradualmente de "
          "sus valores iniciales.")
    print("2. Si una población se vuelve negativa, ln(población) no es real y "
          "la evaluación de V falla. Una población negativa no tiene sentido "
          "físico. Con datos iniciales positivos, la solución exacta mantiene "
          "x(t)=x0*exp(integral(alpha-beta*y)dt)>0; por tanto no alcanza cero "
          "en tiempo finito. Además, V diverge cuando x tiende a cero.")
    print("3. Sí, el período depende de la amplitud: solo en el límite de "
          "oscilaciones pequeñas tiende a 2*pi/sqrt(alpha*gamma). Se mide "
          "al cruzar x=20 porque es el valor de equilibrio x* y la población "
          "nunca cruza x=0.")
    print("4. Al escribir x=gamma/delta+xi e y=alpha/beta+eta y conservar "
          "términos lineales se obtiene xi'=-(beta*gamma/delta)*eta y "
          "eta'=(delta*alpha/beta)*xi. Entonces xi''=-alpha*gamma*xi, "
          "con omega=sqrt(alpha*gamma) y período 2*pi/sqrt(alpha*gamma).")

    print("\nEjercicio 4 (opcional) — Trapecio implícito")
    print("1. El trapecio implícito tiene error global O(h^2) y es A-estable, "
          "por lo que es estable para los pasos de la tabla. RK4 es estable "
          "solo cuando h*|mu| queda dentro de su región de estabilidad; para "
          "mu=-500, los pasos grandes de la tabla no son estables.")
    print("2. Para y'=mu*y, la fórmula da y_(j+1)/y_j=(1+z/2)/(1-z/2), "
          "z=mu*h. Con n=11, h=0.015 y z=-7.5, el factor es -11/19, aprox. -0.579. "
          "Cuando z tiende a menos infinito, el factor tiende a -1: el modo "
          "rígido alterna de signo y apenas se amortigua. Euler hacia atrás "
          "tiene factor 1/(1-z)=2/17, aprox. 0.118, y tiende a cero cuando z tiende "
          "a menos infinito; por eso elimina con rapidez el modo rígido.")


if __name__ == "__main__":
    _tabla_oscilador_libre()
    _tabla_amortiguado()
    _tabla_acoplados()
    _tabla_verlet_energia()
    _tabla_periodo_pendulo()
    _tabla_lotka_volterra()
    _tabla_trapecio_implicito()
    _imprimir_respuestas()


# Respuestas razonadas a las preguntas — Herramienta común:
# El período se estima promediando las separaciones de cruces ascendentes
# interpolados linealmente; con menos de dos cruces no hay un período medible.
#
# Ejercicio 1 — Osciladores armónicos:
# 1. Para Euler, u=omega*x+i*v satisface u'=i*omega*u. Su factor de
#    amplificación tiene módulo sqrt(1+omega^2*h^2)>1 para todo h positivo,
#    por lo que Euler no es estable y la energía crece. RK4 pierde energía
#    con los pasos usados; al dividir h entre dos, la pérdida acumulada baja
#    aproximadamente por 2^5=32.
# 2. Los errores globales de estado son O(h) para Euler y O(h^4) para RK4.
#    Euler da un error grande porque amplifica la energía en cada paso.
#    En RK4, t=10*pi son diez períodos; un error pequeño de fase delta aparece
#    como cos(20*pi+delta)=cos(delta) aprox. 1-delta^2/2. Así, el error de fase en x
#    se cancela a primer orden y el cambio de amplitud, cercano a
#    (1-E_final/E0)/2, domina el error observado.
# 3. El máximo teórico está en omega_r=sqrt(omega0^2-gamma^2/2) y vale
#    F0/[gamma*sqrt(omega0^2-gamma^2/4)]. A mayor gamma corresponde un pico
#    menor y más ancho. La frecuencia de máximo generalmente no coincide con
#    un punto de la malla de separación 0.05 y la integración tiene error.
# 4. Para (x1,x2)=(1,0), los desplazamientos son
#    x1=(cos(omega1*t)+cos(omega2*t))/2 y
#    x2=(cos(omega1*t)-cos(omega2*t))/2. La interferencia entre modos
#    produce las pulsaciones. E1+E2 no incluye la energía
#    kappa*(x1-x2)^2/2 del resorte de acoplamiento.
#
# Ejercicio 2 — Péndulo no lineal:
# 1. A 60 grados E0=0.5 y la barrera superior es E=2. Un aumento relativo
#    mayor que 3 ya permite una vuelta completa; los valores 10 y 100
#    significan que Euler dejó de representar una libración física.
# 2. Euler aumenta energía y puede cambiar el tipo de movimiento. RK4 tiene
#    error pequeño a tiempos moderados, pero puede acumular deriva. Verlet
#    mantiene acotado el error de energía, de orden O(h^2); a tiempos muy
#    largos se espera que conserve mejor la física. Euler y RK4 tienen error
#    global de estado O(h) y O(h^4), respectivamente.
# 3. Cerca de 180 grados el período diverge y el movimiento se demora mucho
#    cerca del equilibrio inestable. Integrar solo hasta 20*pi deja pocos
#    ciclos para estimarlo, de modo que el error relativo es mayor.
# 4. El algoritmo de Verlet dado requiere aceleración independiente de v;
#    el amortiguamiento contiene -gamma*v, por lo que no se puede aplicar.
#
# Ejercicio 3 — Depredador y presa:
# 1. Como la función conservada tiene mínimo en el equilibrio, el aumento
#    numérico de V con Euler corresponde a órbitas que se abren hacia afuera;
#    aumentan la amplitud y el intervalo entre extremos de x.
# 2. Para población negativa el logaritmo no es real y la cantidad no se
#    puede evaluar. Las poblaciones negativas carecen de sentido físico. Con
#    población inicial positiva, x(t)=x0*exp(integral(alpha-beta*y)dt)>0 y
#    no llega a cero en tiempo finito; V diverge cuando x tiende a cero.
# 3. El período depende de la amplitud y solo cerca del equilibrio se aproxima
#    a 2*pi/sqrt(alpha*gamma). Se usa nivel 20=x* para marcar la fase de cada
#    ciclo; x es siempre positiva y no cruza cero.
# 4. La linealización da xi'=-(beta*gamma/delta)*eta y
#    eta'=(delta*alpha/beta)*xi. Entonces xi''=-alpha*gamma*xi y el período
#    de pequeñas oscilaciones es 2*pi/sqrt(alpha*gamma).
#
# Ejercicio 4 (opcional) — Trapecio implícito:
# 1. Su orden global es dos y es A-estable. RK4 tiene una región de
#    estabilidad finita; con mu=-500 necesita h suficientemente pequeño.
# 2. Para la ecuación de prueba el factor del trapecio es
#    (1+z/2)/(1-z/2). Con n=11, h=0.015, z=-7.5 y el factor es -11/19.
#    El límite cuando z tiende a menos infinito es -1, por eso el modo rígido
#    alterna y no se amortigua eficazmente. Euler atrás tiene factor
#    1/(1-z)=2/17 y límite cero: amortigua fuertemente ese modo.
