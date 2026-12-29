# Rúbrica — Práctica 6 (Integrales en física)

- **Alumno:** María Fernanda Falcón Hérnandez
- **Repositorio:** fiscomp_practicas
- **Fecha de revisión:** 28 de diciembre de 2026

Revisión de la Práctica 6

## Resultado de las pruebas automáticas

Corrí `pruebas_practica_06.py` con tu `integrales_fisica.py` y tu `fiscomp`, acomodados en la estructura del repositorio del curso. La tabla resume cuántas pruebas pasaron en cada grupo; en "Detalle" anoto qué falló.

| Grupo de pruebas | Ejercicio | Pasaron | Detalle |
| --- | --- | --- | --- |
| `TestPendulo` | 1 | 5/5 |  |
| `TestDebye` | 2 | 3/3 |  |
| `TestPlaca` | 3 | 3/3 |  |
| `TestScript` | Todos | 1/1 |  |

## Ejercicio 1 — El período del péndulo — 40 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 1a: `punto_medio(f, a, b, n)`, exacta para rectas y con `ValueError` si `n < 2` | 4 | 4 |
| 1b: `trapecio_adaptativo`, con el mismo resultado y el mismo `n` que `adaptativa`, evaluando `f` solo en los puntos nuevos | 8 | 8 |
| 1c: `periodo_pendulo(theta0, n)` con `gauss_legendre` | 4 | 4 |
| 1d: `periodo_directo(theta0, n)` con `punto_medio` | 3 | 3 |
| Bloque principal: errores del punto medio y el trapecio (1a), evaluaciones de las dos adaptativas (1b), tabla de `T/T0` (1c) y orden de convergencia (1d) | 8 | 8 |
| Respuestas a las cuatro preguntas | 13 | 13 |
| **Subtotal Ejercicio 1** | **40** | **40** |

**Observaciones**
- Todo tu Ejercicio 1 está bien: encuentras el cociente `-2` entre los errores, lo relacionas con Simpson y explicas por qué el trapecio converge tan rápido con `K`.

## Ejercicio 2 — La capacidad calorífica de Debye — 28 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 2a: `integrando_debye(x)` que funciona en `x = 0`, en `x` chica y en `x = 800` | 4 | 4 |
| 2b: `integral_debye_infinita(n)` con el cambio de variable `u = 1/(1 + x)` | 3 | 3 |
| 2c: `capacidad_debye(t, n)` | 4 | 4 |
| Bloque principal: errores de la integral infinita (2b) y tabla de `C_V` con la ley `t^3` (2c) | 7 | 7 |
| Respuestas a las tres preguntas | 10 | 10 |
| **Subtotal Ejercicio 2** | **28** | **28** |

**Observaciones**
- Todo tu Ejercicio 2 está bien: explicas el límite de Dulong-Petit, hasta dónde sirve la ley `t^3` y por qué los nodos de Gauss en `[0, 100]` desperdician puntos.

## Ejercicio 3 — El potencial de una placa cargada — 27 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 3a: `gauss_legendre_2d` en un rectángulo cualquiera | 4 | 4 |
| 3a: `potencial_placa(z, n)` | 4 | 4 |
| 3c: `potencial_placa_centro(n)` en coordenadas polares | 3 | 3 |
| Bloque principal: tabla de `V(z)`, `4/z` y `z^3(V - 4/z)` (3b) y comparación de cartesianas y polares en el centro (3c) | 6 | 6 |
| Respuestas a las tres preguntas | 10 | 10 |
| **Subtotal Ejercicio 3** | **27** | **27** |

**Observaciones**
- Hiciste muy bien el Ejercicio 3, incluida la integral en polares que da `8 ln(1 + sqrt(2))`.

## Calidad — 5 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| El script corre completo tal como está en tu repositorio | 2 | 2 |
| Código claro, con docstrings en las funciones | 2 | 2 |
| Reutilizas lo que ya está en `fiscomp` (sin NumPy ni `math`) | 1 | 1 |
| **Subtotal Calidad** | **5** | **5** |

**Observaciones**
- Tu código es claro y todas tus funciones tienen docstring.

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
| Ejercicio 1 — Péndulo | 40 | 40 |
| Ejercicio 2 — Debye | 28 | 28 |
| Ejercicio 3 — Placa cargada | 27 | 27 |
| Calidad | 5 | 5 |
| Penalizaciones | | 0 |
| **Total** | **100** | **100** |

## Comentarios generales y sugerencias

- Hiciste un trabajo excelente: todo funciona y tus respuestas son claras.

## Nota

Si algo de esta revisión no te queda claro, coméntamelo.
