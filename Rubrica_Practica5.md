# Rúbrica — Práctica 5 (Ceros de polinomios en física)

- **Alumno:** María Fernanda Falcón Hérnandez
- **Repositorio:** fiscomp_practicas
- **Fecha de revisión:** 28 de diciembre de 2026

Revisión de la Práctica 5

## Resultado de las pruebas automáticas

Corrí `pruebas_practica_05.py` con tu `polinomios_fisica.py` y tu `fiscomp`, acomodados en la estructura del repositorio del curso. La tabla resume cuántas pruebas pasaron en cada grupo; en "Detalle" anoto qué falló.

| Grupo de pruebas | Ejercicio | Pasaron | Detalle |
| --- | --- | --- | --- |
| `TestHermite` | 1 | 5/5 |  |
| `TestVanDerWaals` | 2 | 4/4 |  |
| `TestLagrange` | 3 | 2/2 |  |
| `TestCadena` | 4 | 4/4 |  |
| `TestScript` | Todos | 1/1 |  |

## Ejercicio 1 — Los nodos del oscilador armónico cuántico — 30 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 1a: `hermite(n, x)` con la recurrencia, regresando `H_n` y `H_n'` | 4 | 4 |
| 1b: `cotas_hermite(n)` con las cotas de la ec. 5.147 | 3 | 3 |
| 1d: `raices_hermite(n)` con `ridders`, en orden creciente, y el `ValueError` sin atrapar | 7 | 7 |
| 1e: `coeficientes_hermite(n)` | 3 | 3 |
| Bloque principal: el intento con Newton (1c), la tabla con la mayor raíz y `sqrt(2n + 1)` hasta encontrar dónde falla (1d) y la comparación con la matriz compañera (1e) | 6 | 6 |
| Respuestas a las tres preguntas | 7 | 7 |
| **Subtotal Ejercicio 1** | **30** | **30** |

**Observaciones**
- Hiciste muy bien el oscilador armónico: tus funciones pasan las pruebas, la tabla con `sqrt(2n + 1)` muestra que los nodos quedan dentro de la región clásica y tus respuestas lo explican bien.

## Ejercicio 2 — Van der Waals: líquido y gas del metano — 25 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 2a: `coeficientes_van_der_waals(P, T)` | 3 | 3 |
| 2a: `volumenes_van_der_waals(P, T)` regresa solo las raíces reales, en orden | 7 | 7 |
| 2c: `punto_critico()` | 2 | 2 |
| Bloque principal: los dos casos con `raices_por_deflacion` y con la matriz compañera (2b), y la tabla cerca del punto crítico (2c) | 5 | 5 |
| Respuestas a las tres preguntas | 8 | 8 |
| **Subtotal Ejercicio 2** | **25** | **25** |

**Observaciones**
- Todo tu Ejercicio 2 está bien: tu código, tus tablas del 2b y el 2c y tus respuestas.

## Ejercicio 3 — El punto de Lagrange L1 — 15 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 3a: `coeficientes_l1(mu)` | 3 | 3 |
| 3a: `distancia_l1(mu)` | 4 | 4 |
| Bloque principal: las cinco raíces, la distancia en km y la comparación con la aproximación de Hill (3b) | 3 | 3 |
| Respuestas a las tres preguntas | 5 | 5 |
| **Subtotal Ejercicio 3** | **15** | **15** |

**Observaciones**
- En el Ejercicio 3 explicas bien por qué Hill funciona mejor para Sol-Tierra (`mu` mucho más chica) y por qué las otras cuatro raíces no tienen sentido físico.

## Ejercicio 4 — Modos normales de una cadena de masas y resortes — 25 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 4a: `polinomio_cadena(N, lam)` con la recurrencia | 3 | 3 |
| 4a: `matriz_cadena(N)` | 2 | 2 |
| 4b: `eigenvalores_cadena(N)` con malla y `ridders`, también con `N` impar | 5 | 5 |
| 4c: `coeficientes_cadena(N)` | 2 | 2 |
| Bloque principal: la comparación con la fórmula exacta y con `metodo_qr` (4b) y la tabla de coeficientes con `horner` (4c) | 5 | 5 |
| Respuestas a las tres preguntas | 8 | 8 |
| **Subtotal Ejercicio 4** | **25** | **25** |

**Observaciones**
- En el Ejercicio 4 relacionas bien la frecuencia más baja con la de una cuerda continua y explicas por qué `metodo_qr` necesita tantas iteraciones.

## Calidad — 5 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| El script corre completo tal como está en tu repositorio | 2 | 2 |
| Código claro, con docstrings en las funciones | 2 | 2 |
| Reutilizas lo que ya está en `fiscomp` (sin NumPy ni `math`) | 1 | 1 |
| **Subtotal Calidad** | **5** | **5** |

**Observaciones**
- Tu código es claro y todas tus funciones tienen docstring.

## Opcional — crédito adicional (hasta 5 pts)

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 3c: deducción de la quíntica de Euler | 5 | 5 |
| **Subtotal Opcional** | **5** | **5** |

**Observaciones**
- Hiciste el opcional: la deducción de la quíntica está completa.

## Penalizaciones (criterios transversales)

| Concepto | Rango | Aplicado |
| --- | --- | ---: |
| Entrega difícil de seguir: varias versiones del archivo y no se distingue cuál es la final | −1 a −2 | 0 |

No descuento por los nombres de tus archivos o carpetas, mientras se entienda dónde está cada cosa y funcione.

**Observaciones**
- No apliqué ninguna penalización.

## Calificación final

| Concepto | Máx | Obtenido |
| --- | ---: | ---: |
| Ejercicio 1 — Oscilador armónico | 30 | 30 |
| Ejercicio 2 — Van der Waals | 25 | 25 |
| Ejercicio 3 — Punto L1 | 15 | 15 |
| Ejercicio 4 — Cadena de masas | 25 | 25 |
| Calidad | 5 | 5 |
| Penalizaciones | | 0 |
| Crédito adicional (opcional) | (+5) | 5 |
| **Total** | **100** | **105** |

## Comentarios generales y sugerencias

- Tu práctica es excelente, y además hiciste el opcional.

## Nota

La suma base es 100 pts; el opcional suma crédito adicional hasta 5 pts. Si algo de esta revisión no te queda claro, coméntamelo.
