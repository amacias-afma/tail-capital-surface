# Enmienda: un σ por vencimiento como lectura principal

Escrita: 24-12-2026, antes de volver a correr. Estado: **aprobada por Álvaro y corrida el 26-12-2026; resultados al final.** Historia: aceptó σ_T por vencimiento el 24-12, pidió reconsiderarlo el 25-12 frente a una curva σ(T), y el 26-12 decidió: **σ_T por vencimiento es la lectura principal; el σ único queda solo como comparación.** Razón: es más realista que la volatilidad dependa del plazo.

## Motivo
Prueba de estructura temporal (`term-structure-test-design.md`): con volatilidad variable en el plazo, el σ único lee 0,217 y 0,030 cuando el cargo es 0,12. Con σ_T por vencimiento se recupera en los tres mercados.
Aviso: la decisión se toma conociendo esa prueba y una exploración de V2 y V2E con σ_T en la semilla 0 (ĥ 0,132 y 0,203), y la prueba del h común, que ya usa σ_T por vencimiento. Se declara en el artículo.

## Cambio de método
- J(σ_1, …, σ_5, h) con un solo h; dado h, se resuelve cada plazo por separado. h ≥ 0 y h ≤ 1/T_max = 0,5.
- Malla fija de σ de 0,10 a 0,24 para todos los casos: valor justo cada 0,005, capital cada 0,02, spline cúbico. Reemplaza el rango [0,8; 1,2]·σ_0.
- Se revisa que σ̂_T² T sea creciente. Si no lo es, se reporta; no se impone.
- Se informa la información útil sobre h, Σ_T I_{h,T}(1 − ρ_T²), en lugar de la correlación única de la Tabla 1.
- Sin otros cambios: trayectorias, familia de coberturas, ajuste cruzado, pesos, ES.

## Corridas
V1, V2, V2b y V2E, con los mercados existentes y las semillas originales (80.000 a 80.009), para comparar con la lectura de σ único, que se conserva como caso restringido.

## Criterios (los de V1 y V2, sin cambios, aplicados a σ_T)
- **V1:** mediana de |σ̂_T − 0,20| < 0,05 puntos en cada plazo, y ĥ ≤ 0,01 en al menos 8 de 10 semillas.
- **V2:** mediana de |ĥ − 0,12| < 0,02, rango intercuartil < 0,03 y mediana de |σ̂_T − 0,15| < 0,5 puntos en cada plazo.
- **V2b y V2E:** descriptivos.

V1 puede no cumplir: tiene poca información sobre h, y σ_T la reduce más. Si falla, se reporta como falla. No se vuelve al σ único para ese caso ni se relaja el criterio.

**Corrección (26-12, después de correr).** El encabezado de esta sección es inexacto. El criterio original de V2 pedía |σ̂ − 0,15| < 0,10 puntos (`remediation-run-c.md`); aquí se escribió 0,5. Con la tolerancia original, V2 no cumple esa parte en 3 de los 5 plazos (error mediano de hasta 0,23 puntos). Los criterios sobre ĥ y los de V1 sí son los originales. El artículo lo declara.

## Qué no se vuelve a correr
G1 y G2 (usan una escala común c sobre GJR, y se conservan con su lectura original, declarada), la comparación de cargos (no ajusta σ) y las Tablas 4 y 5 (usan P fija).

## Curva σ(T): evaluada y no adoptada como estimador
Idea de Álvaro: en vez de cinco σ_T libres, una curva. Forma considerada: varianza media con reversión, σ_T² = θ + (v_0 − θ)(1 − e^{−κT})/(κT).
Información útil sobre h, por proyección lineal alrededor de la verdad (exploratorio, semilla 0):

| Mercado | σ único | Curva, 3 parámetros | Curva, κ fija | σ_T libres |
|---|---|---|---|---|
| Constante | 0,387 | no identificada | 0,086 | 0,084 |
| Creciente | 0,437 | 0,094 | 0,101 | 0,093 |
| Decreciente | 0,392 | 0,077 | 0,080 | 0,075 |

La curva casi no agrega información: el cargo también crece suavemente con T, y una curva suave lo imita igual que cinco números libres. En cambio agrega un supuesto que puede fallar. Uso previsto: interpolar entre vencimientos después de estimar, no estimar h.

**Variante con nivel de largo plazo externo (no corrida; requiere diseño propio).** Si el nivel de largo plazo √θ y la velocidad κ vienen de fuera, por ejemplo de la historia, y solo se ajusta v_0, la información sube a 0,80 (constante), 0,94 (creciente) y 0,83 (decreciente): unas diez veces la de σ_T libres. Costo, en la misma aproximación lineal: 1 punto de error en √θ mueve ĥ en ≈ 0,02, toda la tolerancia; 25 % de error en κ lo mueve en 0,01 o menos. El nivel de largo plazo no puede salir de la volatilidad implícita, porque ya contiene capital.

Otras formas de curva, con uno y con varios subyacentes: `../sim/exploratory/`.

## Divulgación
4 especificaciones nuevas, 40 calibraciones. Sin datos de mercado.
Además, el σ único se repitió en la misma malla como control de código (40 calibraciones): ĥ difiere de la corrida original en a lo más 0,0005 en V1, V2 y V2E, y 0,0044 en V2b.

## RESULTADOS (26-12-2026)
Desde `sim/results_d_verdict.csv`. Medianas de 10 semillas; rango intercuartil entre paréntesis.

| Caso | h puesto | ĥ, σ por vencimiento | ĥ, σ único | Error de ajuste, puntos (por vencimiento / único) | Criterio |
|---|---|---|---|---|---|
| V1, sin cargo | 0 | 0,002 (0,004) | 0,001 (0,002) | 0,04 / 0,04 | **Cumple**: ĥ ≤ 0,01 en 10/10; peor error de σ_T 0,03 |
| V2, con cargo | 0,12 | 0,123 (0,012) | 0,120 (0,002) | 0,10 / 0,11 | **Cumple**: error 0,007; peor error de σ_T 0,23 |
| V2E, otra corrección | 0,12 | **0,257** (0,022) | 0,160 (0,004) | 0,32 / 0,51 | Descriptivo |
| V2b, sin saltos en P | 0,12 | **0,109** (0,011) | 0,478 (0,027) | 2,24 / 2,29 | Descriptivo |

- Sin violaciones de arbitraje estático, sin σ en el borde de la malla y con varianza total creciente en las 40 calibraciones.
- Información útil sobre h: V1 0,02; V2 0,08 (con σ único, 0,40); V2E 0,09; V2b 0,01.
- **V2E empeora.** La regla de corrección ya no mueve ĥ un tercio: lo lleva a más del doble. El error de ajuste baja de 0,51 a 0,32, así que avisa menos. σ̂_T cae con el plazo, de 0,152 a 0,121, cuando la verdadera es 0,15 constante.
- **V2b da un ĥ verosímil por coincidencia.** Con P sin saltos, ĥ = 0,109, muy cerca del 0,12 puesto, y es un error que se compensa: σ̂_T sube de 0,177 a 0,212 cuando la verdadera es 0,15. Solo el mal ajuste, 2,24 puntos, lo delata. Un h razonable no es evidencia de que P sea correcta.
- Coincide con la prueba del h común: allí, Esscher en A1 dio 0,252 con saltos fijos y 0,108 con saltos ajustados. V2E no se ha leído con saltos ajustados.
