# Rúbrica — Práctica 4 (Matrices triangulares, sistemas lineales con objetos y complejidad)

- **Alumno:** María Fernanda Falcón Hérnandez
- **Repositorio:** fiscomp_practicas
- **Fecha de revisión:** 23 de noviembre de 2026

Revisión de la Práctica 4

## Resultado de las pruebas automáticas

Corrí `pruebas_practica_04.py` con tu código acomodado en la estructura del repositorio del curso (tu `matrices.py`, tu `algebra_lineal.py` y tu `complejidad.py`, estén donde estén en tu repositorio). La tabla resume cuántas pruebas pasaron en cada grupo; en "Detalle" anoto qué falló.

| Grupo de pruebas | Ejercicio | Pasaron | Detalle |
| --- | --- | --- | --- |
| `TestMatricesTriangulares` | 1 | 8/8 |  |
| `TestSistemaTriangular` | 2 | 11/11 |  |
| `TestComplejidad` | 3 | 3/3 |  |
| `TestEliminacionGaussiana` | 4a | 9/9 |  |
| `TestSistemaLineal` | 4b | 8/8 |  |
| `TestFactorizacionLU` | 4c y 4d | 8/8 |  |

## Ejercicio 1 — Clases hijas de `Matrix`: matrices triangulares — 20 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| Heredan de `Matrix`, llaman a `super().__init__` y rechazan matrices no cuadradas o con elementos del lado equivocado | 6 | 6 |
| `diagonal()`, `determinant()` e `is_singular()` correctos | 5 | 5 |
| `transpose()` regresa la triangular del otro tipo | 4 | 4 |
| Los mensajes de error dicen qué está mal (y en qué posición) | 2 | 2 |
| Docstrings en las clases y los métodos (`Parameters`, `Returns`, `Raises`) | 3 | 1.5 |
| **Subtotal Ejercicio 1** | **20** | **18.5** |

**Observaciones**
- Tus `LowerTriangularMatrix` y `UpperTriangularMatrix` hacen todo lo que se pedía; con `[[2, 0, 0], [1, 3, 0], [4, 5, 6]]` me dio determinante 36 y la transpuesta sale superior.
- Me gustó que pusieras lo común en una clase intermedia `TriangularMatrix`, como sugería el enunciado.
- Tus docstrings son muy breves y sin secciones; los `__init__` no tienen.

## Ejercicio 2 — La clase `SistemaTriangular` — 25 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| Resuelve sistemas inferiores y superiores (`resolver`, cada sustitución y `residuo`) sin modificar la lista `b` | 8 | 8 |
| `TypeError` y `ValueError` en los casos que pide el enunciado | 4 | 4 |
| `MatrizSingularError` (hija de `ValueError`): atrapas el `ZeroDivisionError` donde se divide y la encadenas con `from`, diciendo en qué renglón está el cero | 5 | 5 |
| `flops` vale exactamente `n^2` y se reinicia en cada resolución | 4 | 4 |
| Docstrings de la clase y de los métodos, con todas las excepciones en `Raises` | 4 | 2 |
| **Subtotal Ejercicio 2** | **25** | **23** |

**Observaciones**
- Tus sustituciones, tu residuo, tus excepciones y tu `flops` funcionan como se pedía.
- Atrapas la división entre cero en el lugar correcto y la conviertes en `MatrizSingularError` con `from`; el mensaje dice el renglón del cero.
- Tus docstrings son de una línea y no dicen qué excepciones levanta cada método.

## Ejercicio 3 — Complejidad: contar y medir — 25 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| El script corre tal como está en tu repositorio y guarda los datos en `datos/` junto al script | 3 | 3 |
| 3a: conteo a mano exacto del producto punto (`2n - 1`) y del producto de matrices (`2n^3 - n^2`), con su orden | 4 | 4 |
| 3b: funciones "contando" y `datos/conteo_flops.dat` con los cuatro conteos exactos, encabezado `#` y cinco columnas | 6 | 6 |
| 3c: `datos/tiempos.dat` con `n` duplicándose, tres columnas, y el exponente `p` calculado con código | 6 | 6 |
| 3d: respuestas a las tres preguntas | 6 | 5 |
| **Subtotal Ejercicio 3** | **25** | **24** |

**Observaciones**
- Tu 3a y tu 3b están bien: tus fórmulas son exactas y tu `conteo_flops.dat` coincide con ellas en todas las filas.
- Mediste ambos tiempos con `n` duplicándose y tu script imprime los exponentes estimados.
- Tus respuestas del 3d son correctas pero muy breves: no dices qué valores de `p` obtuviste.

## Ejercicio 4 — Sistemas lineales con objetos: eliminación gaussiana y LU — 25 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 4a: `EliminacionGaussiana` deja `U`, `b_nuevo` y `L` correctos (también con ceros de redondeo), no modifica `A` ni `b`, y levanta `TypeError`, `ValueError` y `PivoteCeroError` | 9 | 9 |
| 4b: `SistemaLineal` resuelve con `resolver_gauss()`, calcula el residuo y valida sus entradas | 5 | 5 |
| 4c y 4d: `FactorizacionLU` (`L U = A`, varios `b` con la misma factorización, `resolver_lu`, determinante e inversa) | 6 | 6 |
| Diseño: cada pieza usa las anteriores (una sola eliminación, una sola sustitución) en lugar de repetir sus ciclos | 5 | 5 |
| **Subtotal Ejercicio 4** | **25** | **25** |

**Observaciones**
- Tu Gauss, tu LU, el determinante y la inversa funcionan, y levantas las excepciones en los casos que pide el enunciado.
- Respetaste la idea de SOLID que pedía el enunciado: un solo ciclo de eliminación y uno de sustitución, que reutilizan tus demás clases.

## Calidad — 5 pts

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| Código claro y documentado en el Ejercicio 4, una sola versión de cada archivo y se distingue cuál es la final | 5 | 3 |
| **Subtotal Calidad** | **5** | **3** |

**Observaciones**
- Hay una copia de `03_complejidad.py` en `unidades/08_diferencias_finitas/09_alebra_lineal/`, una carpeta que no corresponde; como es idéntica no te descuento, pero confunde.

## Opcionales — crédito adicional (hasta 5 pts)

| Criterio | Máx | Obt. |
| --- | ---: | ---: |
| 4e: `EliminacionConPivoteo`, que resuelve la matriz con pivote cero | 3 | 0 |
| 3e: gráfica log-log de los tiempos, subida al repositorio | 2 | 0 |
| **Subtotal Opcionales** | **5** | **0** |

**Observaciones**
- No entregaste los opcionales.

## Penalizaciones (criterios transversales)

| Concepto | Rango | Aplicado |
| --- | --- | ---: |
| Entrega difícil de seguir: varias versiones de un archivo y no se distingue cuál es la final | −1 a −2 | 0 |

No descuento por los nombres de tus archivos, clases o carpetas, mientras se entienda dónde está cada cosa y funcione.

**Observaciones**
- No te descuento nada en esta sección.

## Calificación final

| Concepto | Máx | Obtenido |
| --- | ---: | ---: |
| Ejercicio 1 — Matrices triangulares | 20 | 18.5 |
| Ejercicio 2 — `SistemaTriangular` | 25 | 23 |
| Ejercicio 3 — Complejidad | 25 | 24 |
| Ejercicio 4 — Gauss y LU con objetos | 25 | 25 |
| Calidad | 5 | 3 |
| Penalizaciones | | 0 |
| Crédito adicional (opcionales) | (+5) | 0 |
| **Total** | **100** | **93.5** |

## Comentarios generales y sugerencias

- Todo tu código funciona.
- Lo que te costó puntos fue la documentación, que quedó muy breve.

## Nota

La suma base es 100 pts; los opcionales suman crédito adicional hasta 5 pts. Si algo de esta revisión no te queda claro, coméntamelo.
