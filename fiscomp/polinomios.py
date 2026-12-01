"""Evaluación y búsqueda de raíces de polinomios."""

from fiscomp.algebra_lineal import menos_lambda_identidad, metodo_qr
from fiscomp.funciones_especiales import PI, coseno
from fiscomp.matrices import Matrix
from fiscomp.raices import newton


def horner(c, x):
    """Evalúa p(x) y p'(x) mediante la regla de Horner."""
    p = 0.0
    dp = 0.0
    for ck in reversed(c):
        dp = dp * x + p
        p = p * x + ck
    return p, dp


def deflacion(c, a):
    """Divide sintéticamente p(x) por (x-a), descartando el residuo."""
    n = len(c) - 1
    q = [0.0] * n
    q[n - 1] = c[n]
    for k in range(n - 1, 0, -1):
        q[k - 1] = c[k] + a * q[k]
    return q


def raices_por_deflacion(c, x0=0.5 + 0.5j, kmax=200, tol=1e-8):
    """Busca todas las raíces con Newton complejo y deflación sucesiva."""
    raices = []
    q = c[:]
    while len(q) > 2:
        raiz, k = newton(lambda x, q=q: horner(q, x)[0],
                         lambda x, q=q: horner(q, x)[1], x0,
                         kmax=kmax, tol=tol)
        if raiz is None:
            raise ArithmeticError(f"Newton no convergió en {kmax} iteraciones "
                                  f"(faltaban {len(q)-1} raíces)")
        raices.append(raiz)
        q = deflacion(q, raiz)
    raices.append(-q[0] / q[1])
    return raices


def matriz_companera(c):
    """Construye la matriz compañera del polinomio con coeficientes c."""
    n = len(c) - 1
    C = [[0.0] * n for _ in range(n)]
    for i in range(n - 1):
        C[i][i + 1] = 1.0
    for j in range(n):
        C[n - 1][j] = -c[j] / c[n]
    return Matrix(C)


def raices_companera(c, desplazamiento=0.0, kmax=1000):
    """Raíces como eigenvalores QR de la matriz compañera desplazada."""
    s = desplazamiento
    valores = metodo_qr(menos_lambda_identidad(matriz_companera(c), s),
                       kmax=kmax)
    return sorted(lam + s for lam in valores)


def legendre(n, x):
    """Evalúa P_n(x) y P'_n(x) con la recurrencia de Bonnet."""
    if n == 0:
        return 1.0, 0.0
    if n == 1:
        return x, 1.0
    anterior, actual = 1.0, x
    for j in range(1, n):
        siguiente = ((2*j + 1)*x*actual - j*anterior)/(j + 1)
        anterior, actual = actual, siguiente
    return actual, n*(anterior - x*actual)/(1.0 - x*x)


def raices_legendre(n, kmax=200, tol=1e-8):
    """Raíces de P_n en orden creciente usando simetría y Newton."""
    raices = [0.0] * n
    for i in range(n // 2):
        x0 = coseno(PI * (4*i + 3) / (4*n + 2))
        raiz, _ = newton(lambda x: legendre(n, x)[0],
                         lambda x: legendre(n, x)[1], x0,
                         kmax=kmax, tol=tol)
        if raiz is None:
            raise ArithmeticError(f"Newton no convergió para la raíz {i} de P_{n}")
        raices[i] = -raiz
        raices[n - 1 - i] = raiz
    return raices
