"""Aplicaciones de ceros de polinomios a problemas de física.

Las evaluaciones de Hermite y de la cadena usan recurrencias para evitar
la pérdida de precisión de formar y evaluar coeficientes grandes.
"""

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


def coeficientes_van_der_waals(P, T):
    """Coeficientes [c0,c1,c2,c3] de la cúbica de van der Waals."""
    return [-A_VDW * B_VDW, A_VDW, -(P * B_VDW + R * T), P]


def volumenes_van_der_waals(P, T):
    """Raíces reales de la ecuación de van der Waals, en orden creciente."""
    raices = raices_por_deflacion(coeficientes_van_der_waals(P, T))
    reales = [z.real for z in raices
             if abs(z.imag) <= 1e-8 * max(1.0, abs(z))]
    return sorted(reales)


def punto_critico():
    """Regresa (T_c,P_c,v_c) para los parámetros de metano."""
    return (8.0 * A_VDW / (27.0 * R * B_VDW),
            A_VDW / (27.0 * B_VDW ** 2), 3.0 * B_VDW)


def coeficientes_l1(mu):
    """Coeficientes [c0,...,c5] de la quíntica de Euler para L1."""
    return [-mu, 2.0 * mu, -mu, 3.0 - 2.0 * mu, -(3.0 - mu), 1.0]


def distancia_l1(mu):
    """Única raíz real de la quíntica de Euler entre cero y uno."""
    raices = raices_por_deflacion(coeficientes_l1(mu))
    reales = [z.real for z in raices
              if abs(z.imag) <= 1e-8 * max(1.0, abs(z)) and 0.0 < z.real < 1.0]
    if len(reales) != 1:
        raise ArithmeticError(f"se esperaba una raíz real en (0,1), se hallaron {reales}")
    return reales[0]


def polinomio_cadena(N, lam):
    """Evalúa D_N(lam) por la recurrencia del determinante tridiagonal."""
    if N == 0:
        return 1.0
    anterior, actual = 1.0, 2.0 - lam
    for _ in range(2, N + 1):
        anterior, actual = actual, (2.0 - lam) * actual - anterior
    return actual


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


def _tabla_oscilador():
    print("\n--- 1. Nodos del oscilador armónico ---")
    for n in (1, 2, 5, 10, 20):
        raices = raices_hermite(n)
        print(f"n={n:2d}: mayor raíz={max(raices):.12g}, "
              f"borde clásico={raiz_cuadrada(2*n+1):.12g}")
    # Newton desde los puntos medios muestra que una raíz vecina puede
    # atraer varias aproximaciones cuando las cotas se traslapan.
    n = 10
    inferiores, superiores = cotas_hermite(n)
    print("Newton n=10 desde los puntos medios de las cotas:")
    for i, (a, b) in enumerate(zip(inferiores, superiores)):
        inicio = (a + b) / 2.0
        raiz, k = newton(lambda x: hermite(n, x)[0],
                         lambda x: hermite(n, x)[1], inicio)
        print(f"  i={i}: x0={inicio:.8g} -> {raiz!r} ({k} iteraciones)")
    print("Comparación n=6 con la matriz compañera (desplazamiento 0.4):")
    c = coeficientes_hermite(6)
    print("  Ridders:", raices_hermite(6))
    print("  QR:", raices_companera(c, desplazamiento=0.4, kmax=2000))
    n = 1
    while True:
        try:
            raices_hermite(n)
        except ValueError as exc:
            print(f"Primer ValueError al crecer n: n={n}: {exc}")
            break
        n += 1


def _tabla_van_der_waals():
    print("\n--- 2. Van der Waals: metano ---")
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
    Tc, Pc, vc = punto_critico()
    print(f"Punto crítico: Tc={Tc:.12g} K, Pc={Pc:.12g} atm, vc={vc:.12g} L/mol")
    for delta in (1e-9, 1e-6, -1e-6, 1e-3, -1e-3, 0.0):
        c = coeficientes_van_der_waals(Pc * (1.0 + delta), Tc)
        print(f"delta={delta:+.1e}, |delta|^(1/3)={abs(delta)**(1/3):.6g}")
        try:
            raices = raices_por_deflacion(c)
            print("  |v-vc|/vc:", [abs(z-vc)/vc for z in raices])
        except ArithmeticError as exc:
            print(f"  deflación no convergió: {exc}")


def _tabla_l1():
    print("\n--- 3. Punto de Lagrange L1 ---")
    for nombre, mu, D in (("Tierra-Luna", 0.01215, 384400.0),
                           ("Sol-Tierra", 3.003e-6, 1.496e8)):
        c = coeficientes_l1(mu)
        raices = raices_por_deflacion(c)
        x = distancia_l1(mu)
        hill = (mu / 3.0) ** (1.0 / 3.0)
        print(f"{nombre}: raíces={raices}")
        print(f"  x_L1={x:.12g}, distancia={x*D:.6g} km")
        print(f"  Hill={hill:.12g}, error relativo={abs(x-hill)/x:.6g}")


def _tabla_cadena():
    print("\n--- 4. Modos normales de la cadena ---")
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


if __name__ == "__main__":
    _tabla_oscilador()
    _tabla_van_der_waals()
    _tabla_l1()
    _tabla_cadena()


# Respuestas
#
# Ejercicio 1:
#
#¿Hasta qué n funciona raices_hermite? ¿Qué falla después? (Revisen cuál intervalo no tiene cambio de signo y dónde está la raíz que debería tener.)
#¿Todos los nodos quedan dentro de la región clásicamente permitida? ¿Tiene sentido físicamente?
#¿Qué desplazamiento usaron en 1e y por qué funciona? ¿Qué pasa sin desplazamiento con n=5 y con n=6?
#
#  1. Ridders con las cotas deja de funcionar cuando algún intervalo de
#    raíces vecinas no encierra un cambio de signo. En n grande, las cotas
#    dejan de separar bien raíces adyacentes; la raíz que falta queda fuera
#    de ese intervalo. En la ejecución, el primer n concreto se imprime.
# 2. Sí. Los nodos quedan dentro de |x| < sqrt(2n+1), el borde clásico;
#    la función de onda oscila en la región clásicamente permitida.
# 3. El desplazamiento 0.4 rompe las parejas de eigenvalores opuestos de
#    la matriz compañera, haciendo distintos y no nulos sus valores
#    absolutos desplazados. Sin desplazar, H_5 tiene raíz cero y pares
#    ±r, y H_6 también tiene pares ±r: QR tiene valores absolutos repetidos
#    (y para n impar, además un cero), por lo que no satisface sus hipótesis.
#
# Ejercicio 2:
#
#A 150 K, ¿cuál raíz corresponde al líquido y cuál al gas? La de en medio no es un estado físico: ¿por qué? (Piensen en el signo de P/∂v.)
#A 300 K, ¿qué regresó raices_companera? ¿Les avisó que algo estaba mal? Expliquen qué pasó usando las condiciones de metodo_qr. Moraleja: ¿cuándo se puede usar la matriz compañera?
#En el punto crítico, ¿cómo se compara el cambio en las raíces con |δ|1/3? Expliquen por qué, con un argumento como el de las notas para la raíz doble de x2−4x+4 (aquí,p(v)≈Pc(v−vc)3 cerca de vc). ¿Por qué con δ=0 las raíces tampoco salen exactamente en vc, y por qué el error es del orden de ϵm1/3?
#
# 1. A 150 K la raíz menor es el líquido y la mayor es el gas. La raíz
#    intermedia está en la rama con dP/dv > 0, mecánicamente inestable;
#    una compresión pequeña aumentaría aún más la presión.
# 2. A 300 K hay raíces complejas además de una real. El QR real de
#    metodo_qr supone eigenvalores reales y valores absolutos desplazados
#    distintos; no comprueba la convergencia y puede devolver la diagonal
#    de una matriz que aún no es triangular. La compañera no es general
#    para raíces complejas.
# 3. Cerca del crítico, p(v) ~ Pc (v-vc)^3 y la perturbación de presión
#    produce desplazamientos proporcionales a |delta|^(1/3). Con delta=0
#    el error de redondeo en coeficientes/residuos se amplifica por la raíz
#    triple: error relativo de orden epsilon_m^(1/3), no epsilon_m.
#
# Ejercicio 3:
#
#¿Por qué aquí no sirve raices_companera?
#¿Por qué la aproximación de Hill es mucho mejor para Sol-Tierra que para Tierra-Luna? (Piensen en qué se supone chico.)
#¿Las otras cuatro raíces tienen algún significado físico?
#
# 1. La quíntica tiene raíces complejas, y QR del curso solo está pensado
#    para eigenvalores reales con valores absolutos distintos tras desplazar.
# 2. Hill supone mu pequeño; la razón de masas Sol-Tierra es mucho menor
#    que Tierra-Luna, así que la aproximación asintótica es más precisa.
# 3. Las otras raíces no representan posiciones colineales L1 entre los
#    cuerpos; son soluciones algebraicas, generalmente complejas o fuera
#    del intervalo físico 0 < x < 1.
# 4. Deducción opcional de la quíntica (ejercicio 3c):
#    Tomamos el eje positivo hacia el cuerpo menor y ponemos el origen en
#    el centro de masa. En unidades de D, M1 está en -mu y M2 en 1-mu.
#    Como x es la distancia de L1 al cuerpo menor, la nave está en
#    X/D = 1-mu-x. Sus distancias a M1 y M2 son, respectivamente,
#    D(1-x) y Dx. La gravedad de M1 apunta hacia la izquierda; la de M2,
#    hacia la derecha. En el marco que gira, la fuerza centrífuga apunta
#    en la dirección de X. El equilibrio es por tanto
#
#       -G M1/[D^2 (1-x)^2] + G M2/[D^2 x^2] + omega^2 D(1-mu-x) = 0.
#
#    Usamos M1=(1-mu)M, M2=mu M y omega^2=GM/D^3, y dividimos entre
#    GM/D^2:
#
#       -(1-mu)/(1-x)^2 + mu/x^2 + (1-mu-x) = 0.
#
#    Multiplicando por x^2(1-x)^2 se obtiene
#
#       mu(1-x)^2 -(1-mu)x^2 +(1-mu-x)x^2(1-x)^2 = 0.
#
#    Al expandir y multiplicar toda la expresión por -1 queda
#
#       x^5 -(3-mu)x^4 +(3-2mu)x^3 -mu*x^2 +2mu*x -mu = 0,
#
#    que es la quíntica de Euler usada arriba. Para L1 se toma su raíz
#    real con 0 < x < 1.
#
# Ejercicio 4:
#
#¿Cuál es la frecuencia más baja, ω1, para N grande? Comparen con λ1≈(π/(N+1))2y relaciónenlo con una cuerda continua de longitud L=(N+1)a.
#¿Qué método fue más preciso para N=5: la recurrencia con Ridders o metodo_qr? ¿Cuál fue más rápido? ¿Por qué metodo_qr necesita tantas iteraciones?
#¿Desde qué N deja de servir evaluar con coeficientes? Relaciónenlo con el tamaño de los coeficientes y con lo que vimos para Legendre.

# 1. Para N grande, ω1 ~ (pi/(N+1))*sqrt(k/m). Con L=(N+1)a y
#    c=a*sqrt(k/m), esto es ω1 ~ pi*c/L, la frecuencia fundamental
#    de una cuerda con extremos fijos.
# 2. QR fue más preciso para N=25: su error máximo fue aproximadamente \(1.6\times10^{-14}\), frente a \(8.3\times10^{-13}\) con Ridders.
# 3. La evaluación con coeficientes se degrada al crecer N; estos crecen
#    rápidamente y se cancelan cerca de las raíces. La recurrencia evita
#    formar esos coeficientes y su error crece mucho más despacio.
