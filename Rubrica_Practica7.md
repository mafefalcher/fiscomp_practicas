# Rúbrica — Práctica 7 (Ecuaciones diferenciales en física)

- **Alumno:** María Fernanda Falcón Hérnandez
- **Repositorio:** fiscomp_practicas
- **Fecha de revisión:** 29 de diciembre de 2026

Revisión de la Práctica 7

## Resultado de las pruebas automáticas

Corrí `pruebas_practica_07.py` con tu `edos_fisica.py` y tu `fiscomp`, acomodados en la estructura del repositorio del curso. La tabla resume cuántas pruebas pasaron en cada grupo; en "Detalle" anoto qué falló.

| Grupo de pruebas | Ejercicio | Pasaron | Detalle |
| --- | --- | --- | --- |
| `TestPeriodo` | Herramienta | 3/3 |  |
| `TestOsciladores` | 1 | 8/8 |  |
| `TestPendulo` | 2 | 4/4 |  |
| `TestLotkaVolterra` | 3 | 3/3 |  |
| `TestTrapecioImplicito` | 4 (opcional) | 2/2 |  |
| `TestScript` | Todos | 1/1 |  |

## Herramienta común — El período — 5 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| `periodo(ts, xs)` con cruces hacia arriba e interpolación lineal | 2 | 2 |
| Funciona con `nivel` distinto de cero | 2 | 2 |
| Levanta `ValueError` con menos de dos cruces | 1 | 1 |
| **Subtotal Herramienta común** | **5** | **5** |

**Observaciones**
- Todo tu `periodo` funciona como se pedía.

## Ejercicio 1 — Osciladores armónicos — 40 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 1a: `f_oscilador` y `energia_oscilador` | 3 | 3 |
| 1b: `f_amortiguado`, con y sin forzamiento | 2 | 2 |
| 1b: `x_amortiguado_exacto` en los tres regímenes | 4 | 4 |
| 1b: `amplitud_teorica` | 2 | 2 |
| 1b: `amplitud_estacionaria` | 3 | 3 |
| 1c: `f_acoplados`, que da las frecuencias de los modos normales | 3 | 3 |
| Bloque principal: tabla de errores y energías con las predicciones (1a), errores del amortiguado y curva de resonancia (1b), modos, pulsaciones y `metodo_qr` (1c) | 9 | 9 |
| Respuestas a las cuatro preguntas | 14 | 14 |
| **Subtotal Ejercicio 1** | **40** | **40** |

**Observaciones**
- Todo tu Ejercicio 1 está bien: explicas por qué Euler es inestable con el oscilador (`mu` imaginario) y por qué RK4 pierde energía como `h^6`.

## Ejercicio 2 — El péndulo no lineal — 27 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| `f_pendulo` y `energia_pendulo` | 2 | 2 |
| 2a: `paso_verlet`, que se puede usar con `resolver_edo` y mantiene la energía acotada | 5 | 5 |
| 2b: `periodo_numerico(theta0, h)` | 3 | 3 |
| Bloque principal: tabla de `(E - E0)/E0` con Euler, RK4 y Verlet (2a) y tabla del período contra la amplitud (2b) | 6 | 6 |
| Respuestas a las cuatro preguntas | 11 | 11 |
| **Subtotal Ejercicio 2** | **27** | **27** |

**Observaciones**
- Todo tu Ejercicio 2 está bien: explicas que con `E > 2` el péndulo da la vuelta y que a tiempos largos Verlet le gana a RK4.

## Ejercicio 3 — Depredador y presa — 23 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| `f_lotka_volterra`, que se anula en el equilibrio | 3 | 3 |
| `cantidad_conservada` | 2 | 2 |
| Bloque principal: `(V - V0)/V0` y extremos de `x` con Euler y RK4, la población negativa con Euler, y los períodos contra `2 pi/sqrt(alfa gamma)` | 6 | 6 |
| Respuestas a las cuatro preguntas | 12 | 12 |
| **Subtotal Ejercicio 3** | **23** | **23** |

**Observaciones**
- Todo tu Ejercicio 3 está bien, incluida la linealización alrededor del equilibrio.

## Calidad — 5 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| El script corre completo tal como está en tu repositorio | 2 | 2 |
| Código claro, con docstrings en las funciones | 2 | 2 |
| Reutilizas lo que ya está en `fiscomp` (sin NumPy ni `math`) | 1 | 1 |
| **Subtotal Calidad** | **5** | **5** |

**Observaciones**
- Tu archivo está bien organizado por ejercicios y documentado.

## Opcional — crédito adicional (hasta 5 pts)

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 4: `paso_trapecio_implicito` y `trapecio_implicito` | 3 | 3 |
| 4: tabla con la ecuación rígida y respuestas | 2 | 2 |
| **Subtotal Opcional** | **5** | **5** |

**Observaciones**
- Hiciste también el trapecio implícito, y funciona.

## Penalizaciones (criterios transversales)

| Concepto | Rango | Aplicado |
| --- | --- | ---: |
| Entrega difícil de seguir: varias versiones del archivo y no se distingue cuál es la final | −1 a −2 | 0 |

No descuento por los nombres de tus archivos o carpetas, mientras se entienda dónde está cada cosa y funcione.

**Observaciones**
- No hubo nada que descontarte aquí.

## Calificación final

| Concepto | Máx | Obtenido |
| --- | ---: | ---: |
| Herramienta común — Período | 5 | 5 |
| Ejercicio 1 — Osciladores | 40 | 40 |
| Ejercicio 2 — Péndulo | 27 | 27 |
| Ejercicio 3 — Depredador y presa | 23 | 23 |
| Calidad | 5 | 5 |
| Penalizaciones | | 0 |
| Crédito adicional (opcional) | (+5) | 5 |
| **Total** | **100** | **105** |

## Comentarios generales y sugerencias

- Hiciste un trabajo excelente, con el opcional incluido.

## Nota

La suma base es 100 pts; el opcional suma crédito adicional hasta 5 pts. Si algo de esta revisión no te queda claro, coméntamelo.
