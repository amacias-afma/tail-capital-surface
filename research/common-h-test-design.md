# Un h común a varios subyacentes · diseño

Escrito: 25-12-2026, antes de correr. Estado: **aprobado por Álvaro y corrido el 26-12-2026; resultados al final.** Idea de Álvaro: h es un costo de capital y no pertenece a una opción ni a un subyacente. Cada subyacente tiene su volatilidad; h se estima con todos, o se compara entre ellos. Con ese h se valoran después opciones poco líquidas.

## Ampliación del 26-12: saltos de P estimados junto con h
**Decisión de Álvaro (26-12): se reabre la línea de V4.** La regla del 15-12 decía que, si G2 no era informativo, V4 se archivaba sin correr y no se usaba para rescatar la línea. G2 no lo fue. Se revierte esa regla de forma explícita, por dos razones posteriores: el h común a varios subyacentes, y un cálculo lineal (26-12, V2, ruido 0,30 puntos) donde liberar los saltos sube el error estándar de h de 0,007 a 0,010. El artículo debe declarar la reversión y que se decidió conociendo G2, V2E y ese cálculo.
Diferencias con V4a: varios subyacentes con un h común, σ por vencimiento, y un mercado fuera de la familia.

**Dos lecturas de P en cada escenario:**
- **PF:** saltos fijos en la P de la mesa. Se ajustan σ_{a,T} y h.
- **PL:** además se ajustan λ_a en [0; 3] y μ_a en [−0,4; 0,2], propios de cada subyacente. δ_a queda fijo en el valor de la mesa.

En PL el valor justo es el de Hedged Monte Carlo en la P de la mesa más la diferencia exacta de la fórmula de Merton entre los dos juegos de saltos. El capital se recalcula en los parámetros estimados y se vuelve a ajustar, hasta que h cambie menos de 0,001 o tres vueltas.
En PL, P es la medida que usa el mercado, con su prima de saltos: h se lee como cargo aparte de esa prima.

**Escenario nuevo, S6, prima sin cargo (heredado de V4a):** como S4, Esscher en A1, A2 y A3, pero con h = 0. Mide si se inventa capital donde solo hay prima de saltos.

**Escenario nuevo, S5, fuera de la familia:** los saltos de A1, A2 y A3 son doble exponenciales (Kou), con la misma intensidad, media y varianza que los de la mesa, y peso 0,6 en la rama de bajada (0,5 en A3). Cargo 0,12. Valor justo del mercado promediando Black–Scholes condicional a los saltos.

**Correcciones y precisiones del 26-12, después de la aprobación y antes de correr:**
- **S5 era imposible en A1.** La mezcla de exponenciales centrada en cero no puede tener media −0,12 y desviación 0,10. Se usa la doble exponencial desplazada: J = c − η·Exp(1) con probabilidad p, c + η·Exp(1) con probabilidad 1 − p, con p = 0,6 en A1 y A2 y 0,5 en A3, y c y η elegidos para igualar media y varianza. Sigue fuera de la familia de Merton, con colas más pesadas y asimétricas.
- Esscher usa la volatilidad de la difusión a un año de cada subyacente.
- La malla de σ tiene 29 valores para el valor justo y 8 para el capital, como la prueba anterior.
- El capital recalculado en PL entra como un cociente contra el capital de la mesa en el σ estimado, para conservar su dependencia de σ.
- El ajuste parte de dos puntos iniciales y se queda con el de menor error. Capital de mercado: semilla 424.243 + a. Ruido: semilla 96.500 + 100·a + s, el mismo en todos los escenarios.
- Cálculo acelerado (regresión en C, programa lineal por generación de filas), comprobado contra el código original: diferencia menor que 1e-12.
- **Prueba técnica con la semilla 90**, fuera del diseño, para comprobar que el código corre. Se vieron sus h, incluidos los de S5. No se cambió ninguna regla.
- **Error corregido en S5.** El valor justo promediado sobre 3 millones de sorteos tenía ruido propio de hasta 0,28 puntos de volatilidad en A1, igual al ruido de cotización. Se reemplaza por la integral de Fourier, comprobada contra la fórmula de Merton (4e-13) y contra simulación (z máximo 2,4). Los ajustes de las semillas 0 y 20 hechos con el precio anterior se descartaron sin leerlos.
- **Precisión de las reglas, escrita antes de leer resultados.** Todas se evalúan en las semillas 20–39. «Recupera» es mediana de |ĥ − h verdadero| < 0,02 y rango intercuartil < 0,03, igual que en la prueba por vencimiento. Las varianzas y el umbral de Q se calculan aparte para PF y para PL.

## Preguntas
1. ¿Juntar subyacentes líquidos recupera h con menos dispersión que cada uno por separado?
2. ¿Comparar los h detecta un cargo distinto, o una P equivocada?
3. ¿El h común permite valorar las opciones de un subyacente con pocas cotizaciones?
4. ¿Estimar los saltos corrige el error de h cuando la P de la mesa está equivocada?
5. ¿Un h común mejora la estimación de los saltos de cada subyacente?

## Formulación
J(σ, h) = Σ_a Σ_i w_{a,i} [C_{a,i} − E_{a,i}(σ_{a,T}) − h T_i Cap*_{a,i}(σ_{a,T})]², con σ libre por subyacente y vencimiento y un solo h. w = 1/(vega · s_a)², con s_a el ruido de las cotizaciones del subyacente: sin eso, los más ruidosos pesarían de más. Dado h, se separa por subyacente y vencimiento.

## Subyacentes (Merton, corrección por deriva)
| | σ_T de la difusión, 1 mes a 2 años | λ_J; μ_J; δ_J | Escala v_a | Papel |
|---|---|---|---|---|
| A1, tipo índice | 0,12 0,13 0,14 0,15 0,16 | 0,5; −0,12; 0,10 | 0,20 | líquido |
| A2, tipo acción | 0,30 0,285 0,27 0,25 0,235 | 1,0; −0,06; 0,15 | 0,30 | líquido |
| A3, tipo divisa | 0,08 constante | 0,8; 0; 0,04 | 0,10 | líquido |
| A4 | 0,20 constante | 0,7; −0,08; 0,12 | 0,24 | poco líquido |

La escala v_a fija strikes F·exp(z·v_a·√T), con los mismos ocho z; volatilidades de la familia de coberturas (v_a; 0,6 v_a; 1,6 v_a), y malla de σ de 0,5 v_a a 1,2 v_a. Para A1 equivale a lo usado hasta ahora, salvo el redondeo de strikes. Ruido: 1,5 % de v_a en volatilidad implícita (A1: 0,30 puntos). Es un supuesto.
A1 a A3: cinco vencimientos por ocho strikes. A4: una sola cotización por vencimiento, la más cercana al forward.

## Escenarios
| | Cargo verdadero | P de la mesa |
|---|---|---|
| S1 | 0,12 en todos | correcta |
| S2 | 0,24 en A2, 0,12 en el resto | correcta |
| S3 | 0,12 | equivocada solo en A1: el mercado usa Esscher |
| S4 | 0,12 | equivocada en A1, A2 y A3: Esscher en los tres |

Esscher con deriva física de 8 % en A1 y A2, y 4 % en A3.

## Estadístico de comparación
Q = Σ_a (ĥ_a − h̄)²/v_a, con v_a la varianza de ĥ_a en las semillas de calibración de S1 y h̄ el promedio ponderado por 1/v_a.

## Semillas
40 por subyacente: 96.000 + 100·a + s, sorteos independientes entre subyacentes. s = 0–19 fijan varianzas y umbral (segundo mayor Q de S1); s = 20–39 evalúan.
Valor justo con Hedged Monte Carlo de ajuste cruzado, para que la dispersión incluya ese error. 20.000 trayectorias, 8.000 de ajuste. 0 ≤ h ≤ 0,5.

## Reglas (fijar antes de correr)
1. **Juntar sirve** si en S1 el h conjunto recupera (mediana del error < 0,02 y rango intercuartil < 0,03) y su rango intercuartil es menor que el del mejor subyacente por separado.
2. **Comparar sirve** si rechaza a lo más 3 de 20 en S1 y al menos 16 de 20 en S2. La detección de S3 se juzga con el mismo 16 de 20 y se informa aparte.
3. S4 es descriptivo. Se espera que el h conjunto salga corrido. Si Q no rechaza, queda como límite: el acuerdo entre subyacentes no prueba que P sea correcta.
Las reglas 1 a 3 se aplican a PF. Las siguientes son de PL:
- **Liberar los saltos corrige P** si el h conjunto recupera en S1, S3 y S4 con PL. Es el caso favorable: Esscher cambia λ y μ pero deja a los saltos dentro de la familia.
- **No inventa capital** si, en S6 con PL, el h conjunto es a lo más 0,02 en al menos 16 de 20 semillas (el 8 de 10 de V4a). Si falla, PL no se adopta aunque cumpla lo demás.
- **Es robusto fuera de la familia** si además recupera en S5. Si no, PL se presenta solo con ese límite.
- **PL pasa a lectura principal** únicamente si cumple las tres. Si corrige P y no inventa capital, pero falla en S5, se reporta junto a PF y decide Álvaro.
- **Mejora de P (descriptivo):** rango intercuartil de λ̂_a y μ̂_a con h común contra h propio, en S1. Predicción: mejora menor que 20 %.
- Se informa también Q con PL en S2: liberar los saltos no debería esconder un cargo distinto.

4. **Extender sirve** si, en S1, el error absoluto mediano en las 35 opciones no cotizadas de A4 es menor que el de cada rival en al menos 16 de 20 semillas.

## Extensión a A4
Con h̄ fijo, la única cotización de cada plazo determina σ_{4,T}. Con eso se valoran las otras siete. Rivales:
- la misma P sin cargo (h = 0), con σ_T reajustada;
- volatilidad implícita plana, la de la cotización disponible;
- la sonrisa de A1 trasladada por z, como diferencia relativa con su volatilidad en el forward: lo que haría una mesa con un subyacente de referencia.

## Límites
- P de A4, colas incluidas, se supone conocida. h es el precio del capital de cola; las colas vienen de P, no de h.
- A4 cotiza sin prima de iliquidez. En un mercado real, esa prima se sumaría y h no la incluye.
- El capital se mide opción por opción, sin compensar entre subyacentes.
- Que h sea común es un supuesto económico: mismos dealers y mismo costo de capital.
- Se debe buscar literatura sobre precio común del riesgo de intermediarios entre clases de activos antes de afirmar novedad.

## Divulgación
6 escenarios × 2 lecturas de P × (3 individuales + 1 conjunta) = 48 especificaciones de h, más 4 formas de valorar A4. Sin datos de mercado.

## RESULTADOS (26-12-2026)
Semillas de evaluación 20–39. Cifras desde `sim/results_common_h_*.csv`.

| Regla | Resultado |
|---|---|
| 1. Juntar sirve (PF) | **Cumple** |
| 2. Comparar sirve (PF) | **Cumple**: rechaza 1/20 en S1 y 20/20 en S2 |
| 2b. Detecta P equivocada en A1, S3 (PF) | **Cumple**: 20/20 |
| Liberar los saltos corrige P (PL en S1, S3, S4) | **Cumple** |
| No inventa capital (PL en S6) | **Cumple**: 20/20 |
| Robusto fuera de la familia (PL en S5) | **No cumple** |
| 4. Extender a A4 | **Cumple**: gana en 19, 20 y 20 de 20 |

h conjunto, mediana (rango intercuartil):

| | Cargo puesto | PF | PL |
|---|---|---|---|
| S1, P correcta | 0,12 | 0,118 (0,010) | 0,114 (0,014) |
| S2, cargo mayor en A2 | 0,24 en A2; 0,12 en el resto | 0,139 (0,013) | 0,143 (0,019) |
| S3, prima de saltos en A1 | 0,12 | 0,187 (0,027) | 0,116 (0,015) |
| S4, prima de saltos en los tres | 0,12 | 0,209 (0,025) | 0,115 (0,019) |
| S5, saltos fuera de la familia | 0,12 | 0,149 (0,013) | 0,197 (0,075) |
| S6, prima sin cargo | 0 | 0,018 (0,006) | 0,000 (0,002) |

- En S1 con PF, el rango intercuartil individual es 0,015 (A1), 0,027 (A2) y 0,025 (A3).
- Q con PL en S2: 14/20. Liberar los saltos esconde parte de un cargo distinto. Con PL, Q no rechaza en S1, S3, S4 ni S6, y rechaza 11/20 en S5.
- A4, error mediano en las opciones no cotizadas, puntos de vol: h común 0,28; sin cargo 0,62; volatilidad plana 0,98; sonrisa de A1 1,08. El caso le es favorable: P de A4 es la correcta y su cargo es el común.
- Saltos con h común contra h propio (PL, S1), rango intercuartil: λ baja 5 %, 6 % y 15 %; μ sube 19 % y 18 % en A1 y A2, y baja 10 % en A3. Se cumple la predicción de una mejora menor que 20 %. Un h común casi no ayuda a estimar P.

**Consecuencia por regla.** PL no pasa a lectura principal. Corrige P y no inventa capital, pero falla en S5: se reporta junto a PF y decide Álvaro.

**Decisión de Álvaro (26-12, conociendo los resultados): PF es la lectura principal y PL se reporta al lado, como control.**

**Exploratorio, no es regla (visto después de los resultados).** En S5, PL queda más lejos del valor puesto que PF en 17 de 20 semillas. Una prueba χ² al 5 % sobre el error de ajuste conjunto de PL rechaza 1/20 en S1, S3, S4 y S6, y 13/20 en S5. El mal ajuste avisa a menudo, no siempre. La prueba no descuenta el error de simulación. Datos: `results_common_h_misfit.csv`.

**Alcance.** Todo es sintético. Esscher deja los saltos dentro de la familia que ajusta PL, y δ se fija en su valor verdadero: S3, S4 y S6 son los casos favorables a PL. S5 es el único que no lo es, y ahí falla.
