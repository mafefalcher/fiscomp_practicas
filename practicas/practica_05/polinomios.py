"""Aplicaciones de ceros de polinomios a problemas de física.

Las evaluaciones de Hermite y de la cadena usan recurrencias para evitar
la pérdida de precisión de formar y evaluar coeficientes grandes. ESTE ES EL QUE ENTREGO
"""

# Permite ejecutar este archivo y las pruebas desde cualquier carpeta del repo.
from pathlib import Path
import sys

_RAIZ_PROYECTO = Path(__file__).resolve().parents[2]
if str(_RAIZ_PROYECTO) not in sys.path:
    sys.path.insert(0, str(_RAIZ_PROYECTO))

import math

from fiscomp.algebra_lineal import metodo_qr
from fiscomp.funciones_especiales import PI, coseno, raiz_cuadrada
from fiscomp.matrices import Matrix
from fiscomp.polinomios import (horner, raices_companera,
                                raices_por_deflacion)
from fiscomp.raices import newton, ridders


# Constantes de van der Waals para metano, en las unidades de motivacion.py.
R = 0.08206
A_VDW = 2.253
B_VDW = 0.04278


# Ejercicio 1a: evaluar H_n y su derivada usando la recurrencia.
def hermite(n, x):
    """Regresa (H_n(x), H'_n(x)) mediante la recurrencia de Hermite."""
    if n == 0:
        return 1.0, 0.0
    if n == 1:
        return 2.0 * x, 2.0
    anterior, actual = 1.0, 2.0 * x
    for j in range(1, n):
        siguiente = 2.0 * x * actual - 2.0 * j * anterior
        anterior, actual = actual, siguiente
    return actual, 2.0 * n * anterior


# Ejercicio 1b: calcular cotas inferiores y superiores de las raíces.
def cotas_hermite(n):
    """Cotas inferiores y superiores para las raíces positivas de H_n."""
    inferiores, superiores = [], []
    paridad = (-1) ** n
    denominador = raiz_cuadrada(2.0 * n + 1.0)
    for i in range(n // 2):
        inferiores.append(PI * (4 * i + 3 - paridad) /
                          (4.0 * denominador))
        superiores.append((4 * i + 6 - paridad) / denominador)
    return inferiores, superiores


# Ejercicio 1d: encontrar las raíces de Hermite con Ridders.
def raices_hermite(n):
    """Regresa las n raíces reales de H_n en orden creciente, con Ridders."""
    inferiores, superiores = cotas_hermite(n)
    positivas = []
    for i, a in enumerate(inferiores):
        b = inferiores[i + 1] if i + 1 < len(inferiores) else superiores[i]
        raiz, _ = ridders(lambda x: hermite(n, x)[0], a, b)
        if raiz is None:
            raise ArithmeticError(f"Ridders no convergió para H_{n} en [{a}, {b}]")
        positivas.append(raiz)
    centro = [0.0] if n % 2 else []
    return [-x for x in reversed(positivas)] + centro + positivas


# Ejercicio 1e: formar los coeficientes de H_n con una recurrencia.
def coeficientes_hermite(n):
    """Coeficientes [c0,...,cn] de H_n, usando la recurrencia en listas."""
    if n == 0:
        return [1.0]
    anterior, actual = [1.0], [0.0, 2.0]
    for j in range(1, n):
        x_actual = [0.0] + actual
        anterior_largo = anterior + [0.0] * (len(x_actual) - len(anterior))
        siguiente = [2.0 * a - 2.0 * j * b
                     for a, b in zip(x_actual, anterior_largo)]
        anterior, actual = actual, siguiente
    return actual


# Ejercicio 2a: coeficientes de la cúbica de van der Waals.
def coeficientes_van_der_waals(P, T):
    """Coeficientes [c0,c1,c2,c3] de la cúbica de van der Waals."""
    return [-A_VDW * B_VDW, A_VDW, -(P * B_VDW + R * T), P]


# Ejercicio 2a: obtener y filtrar las raíces reales de la cúbica.
def volumenes_van_der_waals(P, T):
    """Raíces reales de la ecuación de van der Waals, en orden creciente."""
    raices = raices_por_deflacion(coeficientes_van_der_waals(P, T))
    reales = [z.real for z in raices
             if abs(z.imag) <= 1e-8 * max(1.0, abs(z))]
    return sorted(reales)


# Ejercicio 2b: calcular las constantes críticas del metano.
def punto_critico():
    """Regresa (T_c,P_c,v_c) para los parámetros de metano."""
    return (8.0 * A_VDW / (27.0 * R * B_VDW),
            A_VDW / (27.0 * B_VDW ** 2), 3.0 * B_VDW)


# Ejercicio 3a: coeficientes de la quíntica de Euler.
def coeficientes_l1(mu):
    """Coeficientes [c0,...,c5] de la quíntica de Euler para L1."""
    return [-mu, 2.0 * mu, -mu, 3.0 - 2.0 * mu, -(3.0 - mu), 1.0]


# Ejercicio 3a: seleccionar la raíz real que corresponde a L1.
def distancia_l1(mu):
    """Única raíz real de la quíntica de Euler entre cero y uno."""
    raices = raices_por_deflacion(coeficientes_l1(mu))
    reales = [z.real for z in raices
              if abs(z.imag) <= 1e-8 * max(1.0, abs(z)) and 0.0 < z.real < 1.0]
    if len(reales) != 1:
        raise ArithmeticError(f"se esperaba una raíz real en (0,1), se hallaron {reales}")
    return reales[0]


# Ejercicio 4a: evaluar D_N(lambda) mediante su recurrencia.
def polinomio_cadena(N, lam):
    """Evalúa D_N(lam) por la recurrencia del determinante tridiagonal."""
    if N == 0:
        return 1.0
    anterior, actual = 1.0, 2.0 - lam
    for _ in range(2, N + 1):
        anterior, actual = actual, (2.0 - lam) * actual - anterior
    return actual


# Ejercicio 4a: construir la matriz tridiagonal K de la cadena.
def matriz_cadena(N):
    """Matriz K tridiagonal con 2 en diagonal y -1 en las vecinas."""
    return Matrix([[2.0 if i == j else
                    -1.0 if abs(i - j) == 1 else 0.0
                    for j in range(N)] for i in range(N)])


def _intervalos_cambio_signo(f, a, b, pasos):
    """Malla que conserva también las raíces que caen exactamente en un nodo."""
    h = (b - a) / pasos
    puntos = [a + i * h for i in range(pasos + 1)]
    valores = [f(x) for x in puntos]
    intervalos, exactas = [], []
    for i, (x, y) in enumerate(zip(puntos, valores)):
        if y == 0.0:
            exactas.append(x)
        if i and valores[i - 1] * y < 0.0:
            intervalos.append((puntos[i - 1], x))
    return intervalos, exactas


# Ejercicio 4b: localizar los ceros de D_N con malla y Ridders.
def eigenvalores_cadena(N):
    """Raíces de D_N en orden creciente, localizadas con malla y Ridders."""
    # Para las raíces de los extremos, el espaciado es del orden 1/N^2.
    pasos = max(400, 4 * (N + 1) ** 2)
    f = lambda lam: polinomio_cadena(N, lam)
    intervalos, exactas = _intervalos_cambio_signo(f, 0.0, 4.0, pasos)
    raices = list(exactas)
    for a, b in intervalos:
        raiz, _ = ridders(f, a, b)
        if raiz is not None:
            raices.append(raiz)
    raices.sort()
    # Deduplica en caso de una raíz de malla compartida con un intervalo.
    unicas = []
    for x in raices:
        if not unicas or abs(x - unicas[-1]) > 1e-12:
            unicas.append(x)
    if len(unicas) != N:
        raise ArithmeticError(f"la malla encontró {len(unicas)} raíces para N={N}")
    return unicas


# Ejercicio 4c: formar los coeficientes de D_N con una recurrencia.
def coeficientes_cadena(N):
    """Coeficientes [c0,...,cN] de D_N aplicando la recurrencia a listas."""
    if N == 0:
        return [1.0]
    anterior, actual = [1.0], [2.0, -1.0]
    for _ in range(2, N + 1):
        # (2-lambda) actual - anterior
        multiplicado = [2.0 * c for c in actual] + [0.0]
        for k, c in enumerate(actual):
            multiplicado[k + 1] -= c
        anterior_largo = anterior + [0.0] * (len(multiplicado) - len(anterior))
        siguiente = [a - b for a, b in zip(multiplicado, anterior_largo)]
        anterior, actual = actual, siguiente
    return actual


def _imprime_raices_etiquetadas(etiqueta, raices):
    print(etiqueta)
    for z in sorted(raices, key=lambda q: (q.real, q.imag)):
        print(f"  {z!r}")


# Salida de los ejercicios 1b, 1c y 1e, además de las raíces del 1d.
def _tabla_oscilador():
    # Ejercicio 1a: mostrar la evaluación por recurrencia y la derivada.
    print("\n--- Ejercicio 1a: polinomios de Hermite y sus derivadas ---")
    for n, x in ((0, 0.5), (1, 0.5), (3, 0.5), (4, 0.5)):
        H, dH = hermite(n, x)
        print(f"H_{n}({x:g})={H:.12g}, H_{n}'({x:g})={dH:.12g}")

    # Ejercicio 1b: imprimir cotas y los intervalos propuestos para Ridders.
    print("\n--- Ejercicio 1b: cotas para las raíces positivas de H_10 ---")
    inferiores, superiores = cotas_hermite(10)
    print(f"{'i':>3} {'cota inferior':>16} {'cota superior':>16} "
          f"{'intervalo para Ridders':>28}")
    for i, (a, b) in enumerate(zip(inferiores, superiores)):
        extremo_derecho = inferiores[i + 1] if i + 1 < len(inferiores) else b
        print(f"{i:3d} {a:16.8f} {b:16.8f} "
              f"[{a:.8f}, {extremo_derecho:.8f}]")

    # Ejercicio 1d: raíces ordenadas y comparación con el borde clásico.
    print("\n--- Ejercicio 1d: nodos del oscilador armónico ---")
    # Ejercicio 1d: raíces ordenadas y comparación con el borde clásico.
    for n in (1, 2, 5, 10, 20):
        raices = raices_hermite(n)
        print(f"n={n:2d}: mayor raíz={max(raices):.12g}, "
              f"borde clásico={raiz_cuadrada(2*n+1):.12g}")
    # Ejercicio 1c: Newton desde puntos medios puede converger a raíces
    # distintas de la que se quería encontrar.
    n = 10
    inferiores, superiores = cotas_hermite(n)
    print("\n--- Ejercicio 1c: Newton desde puntos medios de las cotas (n=10) ---")
    for i, (a, b) in enumerate(zip(inferiores, superiores)):
        inicio = (a + b) / 2.0
        raiz, k = newton(lambda x: hermite(n, x)[0],
                         lambda x: hermite(n, x)[1], inicio)
        print(f"  i={i}: x0={inicio:.8g} -> {raiz!r} ({k} iteraciones)")
    # Ejercicio 1e: comparar Ridders con la matriz compañera.
    print("\n--- Ejercicio 1e: matriz compañera para H_6 ---")
    c = coeficientes_hermite(6)
    print("  Ridders:", raices_hermite(6))
    print("  QR:", raices_companera(c, desplazamiento=0.4, kmax=2000))
    print("  Sin desplazamiento:")
    for grado in (5, 6):
        try:
            print(f"    H_{grado}: {raices_companera(coeficientes_hermite(grado), kmax=2000)}")
        except (ArithmeticError, ZeroDivisionError, ValueError) as exc:
            print(f"    H_{grado}: el cálculo falla por incumplirse las hipótesis de QR ({exc})")
    # Ejercicio 1d: localizar el primer n para el que Ridders falla.
    n = 1
    while True:
        try:
            raices_hermite(n)
        except ValueError as exc:
            print(f"Primer ValueError al crecer n: n={n}: {exc}")
            break
        n += 1


# Salida de los ejercicios 2a, 2b y 2c.
def _tabla_van_der_waals():
    print("\n--- Ejercicio 2a: Van der Waals para el metano ---")
    # Ejercicio 2a: coeficientes, raíces por deflación y volúmenes reales.
    for T, P in ((150.0, 10.0), (300.0, 10.0)):
        c = coeficientes_van_der_waals(P, T)
        print(f"T={T:g} K, P={P:g} atm; coeficientes={c}")
        try:
            _imprime_raices_etiquetadas("  deflación:", raices_por_deflacion(c))
        except ArithmeticError as exc:
            print(f"  deflación no convergió: {exc}")
        try:
            print("  compañera:", raices_companera(c, desplazamiento=1.0,
                                                   kmax=2000))
        except (ArithmeticError, ZeroDivisionError, ValueError) as exc:
            print(f"  QR no convergió: {exc}")
        print("  volúmenes reales:", volumenes_van_der_waals(P, T))
        if T == 300.0:
            print(f"  gas ideal RT/P={R*T/P:.12g} L/mol")
    # Ejercicio 2b: calcular el punto crítico del metano.
    print("\n--- Ejercicio 2b: punto crítico y raíz triple ---")
    Tc, Pc, vc = punto_critico()
    print(f"Punto crítico: Tc={Tc:.12g} K, Pc={Pc:.12g} atm, vc={vc:.12g} L/mol")
    # Ejercicio 2c: mostrar la sensibilidad de las raíces cerca del crítico.
    print("\n--- Ejercicio 2c: sensibilidad de las raíces cerca del crítico ---")
    for delta in (1e-9, 1e-6, -1e-6, 1e-3, -1e-3, 0.0):
        c = coeficientes_van_der_waals(Pc * (1.0 + delta), Tc)
        print(f"delta={delta:+.1e}, |delta|^(1/3)={abs(delta)**(1/3):.6g}")
        try:
            raices = raices_por_deflacion(c)
            print("  |v-vc|/vc:", [abs(z-vc)/vc for z in raices])
        except ArithmeticError as exc:
            print(f"  deflación no convergió: {exc}")


# Salida de los ejercicios 3a y 3b.
def _tabla_l1():
    print("\n--- Ejercicio 3a: raíces y distancia a L1 ---")
    resultados = []
    # Ejercicio 3a: raíces de la quíntica y distancia a L1.
    for nombre, mu, D in (("Tierra-Luna", 0.01215, 384400.0),
                           ("Sol-Tierra", 3.003e-6, 1.496e8)):
        c = coeficientes_l1(mu)
        raices = raices_por_deflacion(c)
        x = distancia_l1(mu)
        hill = (mu / 3.0) ** (1.0 / 3.0)
        print(f"{nombre}: raíces={raices}")
        print(f"  x_L1={x:.12g}, distancia={x*D:.6g} km")
        resultados.append((nombre, x, hill))
    # Ejercicio 3b: aproximación de Hill y error relativo.
    print("\n--- Ejercicio 3b: comparación con la aproximación de Hill ---")
    for nombre, x, hill in resultados:
        print(f"{nombre}: Hill={hill:.12g}, error relativo={abs(x-hill)/x:.6g}")


def _tabla_deduccion_l1():
    """Expone la deducción opcional de la quíntica de Euler (ejercicio 3c)."""
    print("\n--- Ejercicio 3c (opcional): deducción de la quíntica de Euler ---")
    print("En unidades de D, M1 está en -mu, M2 en 1-mu y el punto entre ellos")
    print("está en X/D=1-mu-x, a distancias D(1-x) y Dx, respectivamente.")
    print("El equilibrio dimensional en el marco rotante es:")
    print("  -GM1/[D^2(1-x)^2] + GM2/[D^2 x^2] + omega^2 D(1-mu-x)=0")
    print("Al sustituir M1=(1-mu)M, M2=mu M y omega^2=GM/D^3, y dividir")
    print("entre GM/D^2, resulta:")
    print("  -(1-mu)/(1-x)^2 + mu/x^2 + (1-mu-x) = 0")
    print("Multiplicando por x^2(1-x)^2 y expandiendo:")
    print("  x^5 -(3-mu)x^4 +(3-2mu)x^3 -mu*x^2 +2mu*x -mu = 0")


# Salida de los ejercicios 4b y 4c, con la comparación del 4b.
def _tabla_cadena():
    print("\n--- Ejercicios 4a, 4b y 4c: modos normales de la cadena ---")
    for N in (10, 25):
        exactos = [2.0 - 2.0*coseno(j*PI/(N+1)) for j in range(1, N+1)]
        numericos = eigenvalores_cadena(N)
        qr = metodo_qr(matriz_cadena(N), kmax=2000)
        qr.sort()
        print(f"N={N}: recurrencia/Ridders vs fórmula y QR")
        print("  máximo error Ridders:", max(abs(a-b) for a,b in zip(numericos, exactos)))
        print("  máximo error QR:      ", max(abs(a-b) for a,b in zip(qr, exactos)))
        print("  lambda, Ridders, exacta, QR:")
        for vals in zip(numericos, exactos, qr):
            print("   ", *(f"{v:.12g}" for v in vals))
    for N in (10, 20, 40):
        c = coeficientes_cadena(N)
        lambdas = [2.0 - 2.0*coseno(j*PI/(N+1)) for j in range(1, N+1)]
        err_rec = max(abs(polinomio_cadena(N, x)) for x in lambdas)
        err_horner = max(abs(horner(c, x)[0]) for x in lambdas)
        pasos = max(400, 4*(N+1)**2)
        cambios, _ = _intervalos_cambio_signo(lambda x: horner(c, x)[0],
                                               0.0, 4.0, pasos)
        print(f"N={N}: max|c|={max(map(abs,c)):.6g}, "
              f"max|D rec|={err_rec:.3e}, max|Horner|={err_horner:.3e}, "
              f"cambios Horner={len(cambios)}")


def _imprimir_respuestas():
    """Imprime las respuestas razonadas a las preguntas de la práctica."""
    print("\n--- Respuestas a las preguntas de la Práctica 5 ---")
    print("\nEjercicio 1 — Nodos del oscilador armónico")
    print("1. Con estas cotas e intervalos, Ridders funciona hasta n=21 y "
          "falla por primera vez en n=22. Para i=9, el intervalo "
          "[4.4490, 4.9174] no cambia de signo. La décima raíz positiva, "
          "aproximadamente 4.939834, queda justo a la derecha del intervalo; "
          "por eso no queda encerrada por el par de cotas que le corresponde.")
    print("2. Sí. Todos los nodos calculados quedan dentro de la región "
          "clásicamente permitida, |x| < sqrt(2n+1). Esto concuerda con que "
          "la función de onda oscila donde la energía supera al potencial.")
    print("3. Se usa s=0.4: al desplazar las raíces de H_6 se obtienen valores "
          "no nulos y con módulos distintos, lo que permite aplicar QR. Sin "
          "desplazamiento, H_5 incluye el eigenvalor cero y pares opuestos; "
          "la matriz compañera es singular y QR falla. Para H_6 hay pares "
          "opuestos con el mismo módulo; QR no converge bajo sus hipótesis.")

    print("\nEjercicio 2 — Van der Waals")
    print("1. A 150 K y 10 atm, la raíz menor corresponde al líquido y la "
          "mayor al gas. La raíz intermedia pertenece a una rama con "
          "dP/dv>0, que es mecánicamente inestable: al comprimir el gas, la "
          "presión disminuye en vez de aumentar y oponerse a la compresión.")
    print("2. A 300 K, la cúbica tiene una raíz real y dos complejas conjugadas. "
          "El QR implementado aquí está diseñado para eigenvalores reales "
          "con módulos desplazados distintos; por eso no es adecuado para "
          "obtener todas las raíces de esta ecuación.")
    print("3. En el punto crítico hay una raíz triple y localmente el "
          "polinomio tiene comportamiento cúbico en v-vc. Una perturbación "
          "delta en los datos puede desplazar las raíces en una cantidad del "
          "orden de |delta|^(1/3); así, errores pequeños en los coeficientes "
          "o en el redondeo pueden causar cambios mucho mayores en las raíces.")

    print("\nEjercicio 3 — Punto de Lagrange L1")
    print("1. La quíntica tiene raíces complejas, mientras que el método QR "
          "disponible solo se aplica de forma fiable a eigenvalores reales "
          "que satisfacen sus condiciones sobre los valores absolutos.")
    print("2. Hill se obtiene suponiendo que mu es pequeño. La razón de masas "
          "del sistema Sol-Tierra es mucho menor que la de Tierra-Luna; por "
          "eso se cumple mejor esa hipótesis y el error relativo es menor "
          "para Sol-Tierra.")
    print("3. En la definición de esta práctica, x es la distancia entre el "
          "cuerpo menor y L1 medida en unidades de D. Por tanto, solo la "
          "raíz real en 0<x<1 representa la posición física de L1. Las otras "
          "cuatro soluciones no representan esa distancia física.")
    print("La deducción solicitada en el inciso opcional 3c aparece arriba, "
          "en la sección titulada 'Ejercicio 3c'.")

    print("\nEjercicio 4 — Modos normales de la cadena")
    print("1. Para N grande, lambda_1 aprox. (pi/(N+1))^2 y "
          "omega_1 aprox. pi*sqrt(k/m)/(N+1). Con L=(N+1)a y "
          "c=a*sqrt(k/m), resulta omega_1 aprox. pi*c/L, la frecuencia "
          "fundamental de una cuerda con extremos fijos.")
    print("2. Para N=25, en la salida QR fue más preciso: el error máximo "
          "fue aproximadamente 1.55e-14, frente a 8.29e-13 con Ridders. "
          "Ridders requiere menos trabajo en esta implementación: evalúa "
          "la recurrencia para aislar cada raíz, mientras que QR realiza "
          "muchas iteraciones de operaciones matriciales. QR converge "
          "lentamente porque eigenvalores cercanos hacen lenta la "
          "triangularización sin desplazamientos ni deflación.")
    print("3. La evaluación con coeficientes empieza a fallar claramente en "
          "N=20: Horner solo detecta 18 cambios de signo, en vez de 20, y su "
          "residuo ya es grande. En N=40 el resultado es inservible. Los "
          "coeficientes crecen rápidamente y sus términos se cancelan cerca "
          "de las raíces; la recurrencia evita formar esos coeficientes.")


if __name__ == "__main__":
    _tabla_oscilador()
    _tabla_van_der_waals()
    _tabla_l1()
    _tabla_deduccion_l1()
    _tabla_cadena()
    _imprimir_respuestas()


# Respuestas a las preguntas (también se imprimen al ejecutar el archivo).
#
# Ejercicio 1 — Nodos del oscilador armónico:
# Pregunta 1. Con las cotas e intervalos indicados, Ridders funciona hasta
#    n=21 y falla por primera vez en n=22. Para i=9, [4.4490, 4.9174] no
#    cambia de signo. La décima raíz positiva, x aprox. 4.939834, queda justo a la
#    derecha del intervalo; al usar la cota inferior vecina como extremo,
#    el intervalo deja de encerrar esa raíz.
# Pregunta 2. Sí: los nodos calculados satisfacen |x|<sqrt(2n+1), por lo
#    que quedan dentro de la región clásicamente permitida, donde la
#    función de onda oscila.
# Pregunta 3. Se usa el desplazamiento s=0.4. Para H_6, al restar s las
#    raíces desplazadas son no nulas y sus módulos son distintos. Sin
#    desplazamiento, H_5 contiene el eigenvalor cero y pares opuestos, por
#    lo que la compañera es singular y QR falla. H_6 tiene pares opuestos
#    de igual módulo, condición que impide la convergencia de QR.
#
# Ejercicio 2 — Van der Waals:
# Pregunta 1. A 150 K y 10 atm, la raíz menor corresponde al volumen del
#    líquido y la mayor al del gas. La raíz intermedia está en una rama con
#    dP/dv>0; es mecánicamente inestable porque al comprimir el gas la
#    presión disminuye, en lugar de oponerse a la perturbación.
# Pregunta 2. A 300 K hay una raíz real y dos complejas conjugadas. El QR
#    disponible está diseñado para eigenvalores reales con módulos
#    desplazados distintos, así que no puede obtener de forma fiable las
#    raíces complejas de esta cúbica.
# Pregunta 3. En el punto crítico la raíz es triple y el polinomio tiene
#    comportamiento local cúbico en v-vc. Una perturbación delta puede
#    desplazar las raíces en el orden de |delta|^(1/3), amplificando los
#    errores de coeficientes y de redondeo.
#
# Ejercicio 3 — Punto de Lagrange L1:
# Pregunta 1. La quíntica tiene raíces complejas; el método QR de estas
#    notas solo es fiable para eigenvalores reales que satisfagan sus
#    condiciones sobre los módulos desplazados.
# Pregunta 2. Hill supone mu pequeño. La razón de masas Sol-Tierra es mucho
#    menor que la de Tierra-Luna, por lo que la hipótesis se cumple mejor y
#    la aproximación tiene menor error relativo para Sol-Tierra.
# Pregunta 3. x representa la distancia de L1 al cuerpo menor en unidades
#    de D. Solo la raíz real con 0<x<1 corresponde a la posición física
#    buscada; las demás soluciones no representan esa distancia.
#
# Ejercicio 3c opcional — Deducción de la quíntica:
#    En unidades de D, M1 está en -mu y M2 en 1-mu. El punto entre ellos
#    está en X/D=1-mu-x y sus distancias a M1 y M2 son D(1-x) y Dx.
#    El equilibrio rotante es
#       -GM1/[D^2(1-x)^2] + GM2/[D^2 x^2] + omega^2 D(1-mu-x)=0.
#    Al sustituir M1=(1-mu)M, M2=mu M y omega^2=GM/D^3, y dividir entre
#    GM/D^2, resulta
#       -(1-mu)/(1-x)^2 + mu/x^2 + (1-mu-x)=0.
#    Multiplicando por x^2(1-x)^2 y expandiendo se obtiene
#       x^5-(3-mu)x^4+(3-2mu)x^3-mu*x^2+2mu*x-mu=0.
#
# Ejercicio 4 — Modos normales de la cadena:
# Pregunta 1. Para N grande, lambda_1 aprox. (pi/(N+1))^2 y
#    omega_1 aprox. pi*sqrt(k/m)/(N+1). Con L=(N+1)a y c=a*sqrt(k/m), esto da
#    omega_1 aprox. pi*c/L, la frecuencia fundamental de una cuerda con extremos
#    fijos.
# Pregunta 2. Para N=25, QR es más preciso en los valores calculados: el
#    error máximo es aproximadamente 1.55e-14, frente a 8.29e-13 con
#    Ridders. En costo de cómputo, Ridders es más rápido en esta
#    implementación porque evalúa la recurrencia para cada raíz; QR hace
#    muchas iteraciones de operaciones matriciales. La cercanía entre
#    eigenvalores ralentiza la triangularización sin desplazamientos ni
#    deflación.
# Pregunta 3. La evaluación con coeficientes deja de ser fiable desde
#    N=20: Horner solo detecta 18 cambios en vez de 20 y da un residuo
#    grande. Para N=40 falla gravemente. Los coeficientes crecen con N y
#    se cancelan al evaluar cerca de las raíces; la recurrencia evita esa
#    cancelación asociada a formar y evaluar los coeficientes.
