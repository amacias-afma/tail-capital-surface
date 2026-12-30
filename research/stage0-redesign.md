# Etapa 0 rediseñada · ¿se puede medir un cargo de capital aquí?

Escrito: 26-12-2026, antes de correr. Estado: **aprobada por Álvaro y corrida el 26-12-2026, con el umbral de 0,06; resultados al final.** Reemplaza a `stage0-detection.md` (15-12, nunca corrido). Álvaro (26-12): la etapa se mantiene; sin ella el método pierde fuerza.

## Por qué se rediseña
- El umbral anterior (I_h ≥ 0,30, correlación ≤ 0,98) se fijó para un subyacente y un σ único, y no tiene unidades que se puedan interpretar.
- El método principal cambió: varios subyacentes, σ por vencimiento, un h común.
- La prueba del h común mostró que, con saltos fijos, una prima de saltos sin cargo da ĥ ≈ 0,018 con poca dispersión. Una detección basada en una sola lectura la llamaría cargo.

Se conserva la idea original: tres salidas, y decidir si se puede mirar antes de mirar ĥ.

## Parte A. ¿Es evaluable? (no usa ĥ)
**Cargo mínimo detectable:** el menor h que la malla permitiría distinguir de cero con 80 % de probabilidad, con un test de una cola al 5 %.

h_det = (1,645 + 0,842) · s_h, con s_h = k / √(Σ_a Σ_T I_{h,a,T}(1 − ρ_{a,T}²))

- La suma es la información útil sobre h, con los pesos de ruido de cada subyacente. σ se calibra con h = 0.
- k = 1,3 corrige por el error de simulación: en la prueba del h común la desviación de ĥ fue 0,0092 y la aproximación lineal da 0,0070.
- **Evaluable si h_det ≤ 0,06.** Si no, el resultado es «no evaluable» y no se informa ĥ como evidencia.

El umbral 0,06 es una decisión económica: el menor costo de capital que interesa poder ver. Se fija conociendo las aproximaciones ya calculadas (0,02 para los tres subyacentes con saltos).

## Parte B. ¿Hay cargo?
Con las dos lecturas del h conjunto: saltos fijos (PF) y saltos ajustados (PL). Límite inferior ĥ − 1,645·s y superior ĥ + 1,645·s, con s propio de cada lectura, medido en las semillas de calibración.

| Salida | Condición |
|---|---|
| **Hay cargo** | el límite inferior es mayor que 0 en las dos lecturas |
| **No hay cargo material** | el límite superior es menor que 0,02 en las dos |
| **No resuelto** | cualquier otro caso |

## Parte C. ¿Se puede confiar en el nivel?
Aviso «P en duda» si |ĥ_PF − ĥ_PL| o el error de ajuste de PL superan su umbral: el segundo valor mayor en las semillas de calibración con P correcta. El aviso no cambia la salida de B: dice que hay cargo, pero que su nivel no es confiable.

## Validación
Tres subyacentes de la prueba del h común, mismas mallas, ruido de 1,5 % de v_a y mismo código. Semillas nuevas s = 100–139: 100–119 calibran s y umbrales (caso E2), 120–139 evalúan.

| Caso | Mercado | P de la mesa | Se espera |
|---|---|---|---|
| E1 | saltos, h = 0 | correcta | no «hay cargo» |
| E2 | saltos, h = 0,12 | correcta | «hay cargo», sin aviso |
| E3 | saltos, h = 0,04 | correcta | «hay cargo»; mide la potencia cerca de h_det |
| E4 | prima de saltos (Esscher), h = 0 | sin la prima | no «hay cargo» |
| E5 | prima de saltos (Esscher), h = 0,12 | sin la prima | «hay cargo», con aviso |
| E6 | saltos, h = 0 | sin saltos en PF; PL parte de λ = 0 y ajusta λ y μ, con δ en su valor | no «hay cargo» |
| E7 | saltos, h = 0,12 | igual que E6 | «hay cargo», con aviso |
| E8 | A4 con una cotización por plazo | correcta | «no evaluable»: σ calza cada precio y no queda información |
| E9 | Black–Scholes en los tres, h = 0 | sin saltos | descriptivo: poca cola, poca información |

### Precisiones del 26-12, después de la aprobación y antes de correr
- **Semillas de los sorteos: 97.000 + 100·a + (s − 100); ruido: 97.600 + 100·a + (s − 100).** La fórmula de la prueba anterior habría repetido sorteos: A1 con s = 100 usa los mismos que A2 con s = 0.
- **P sin saltos (E6, E7, E9):** PF tiene λ = 0. PL ajusta λ en [0; 3] y μ en [−0,4; 0,2], con δ en su valor, desde dos puntos: λ = 0 y λ = 0,5, ambos con μ = −0,05. La malla de σ llega a 1,5·v_a en vez de 1,2·v_a, porque σ debe absorber los saltos que faltan; mismo paso.
- **Parte A:** con h = 0, cada σ_{a,T} se ajusta por separado en la P de la mesa (PF); ahí se calculan la información y h_det, para cada caso y semilla.
- «Hay cargo» exige que el caso sea evaluable.
- Cada subyacente usa los mismos sorteos y el mismo ruido estándar en todos los casos.
- Prueba técnica con la semilla 190, fuera del diseño: se vieron sus h y h_det en todos los casos. No se cambió ninguna regla ni umbral.
- En E8, la malla de A4 se reduce a la cotización más cercana al forward de cada plazo.

## Reglas (fijar antes de correr)
1. **No inventa:** «hay cargo» en a lo más 3 de 20 semillas en E1, en E4 y en E6.
2. **Detecta:** «hay cargo» en al menos 16 de 20 en E2 y en E3.
3. **Reconoce lo no evaluable:** 20 de 20 en E8.
4. **Avisa:** aviso en a lo más 3 de 20 en E2, y en al menos 16 de 20 en E5 y en E7.

- Cumple 1, 2 y 3: la etapa 0 entra al método como primer paso. Si además cumple 4, entra con el aviso; si no, entra sin él y se declara.
- Falla 1, 2 o 3: se informa la falla. No se mueven umbrales. La etapa se presenta solo con la parte A.
- En E1 se informa cuántas semillas dan «no material» y cuántas «no resuelto», sin exigir un mínimo.

## Límites
- Detecta un cargo, no prueba que sea capital: una prima que P no pueda representar ni ajustando los saltos se leerá como cargo.
- E5, E6 y E7 dejan los saltos dentro de la familia que se ajusta. Fuera de ella, la prueba del h común ya mostró que PL falla.
- s se mide con mercados sintéticos. En un caso real habría que simularlo bajo la P de la mesa.
- Las pruebas de P contra la historia (cobertura y cola fuera de muestra) son previas y no se validan aquí.

## Divulgación
9 casos, 2 lecturas. Sin datos de mercado. Diseñada conociendo la prueba del h común.

## RESULTADOS (26-12-2026)
Semillas 120–139. Desde `sim/results_stage0_*.csv`.

| Regla | Resultado |
|---|---|
| 1. No inventa | **Cumple**: 0/20 en E1, en E4 y en E6 |
| 2. Detecta | **Cumple**: 20/20 con h = 0,12 y 18/20 con h = 0,04 |
| 3. Reconoce lo no evaluable | **Cumple**: 20/20 en E8 |
| 4. Avisa | **No cumple**: 6/20 avisos falsos en E2 (máximo 3) y 14/20 en E7 (mínimo 16); 20/20 en E5 |

**Consecuencia por regla:** la etapa 0 entra al método como primer paso, sin el aviso «P en duda», y se declara que el aviso falló.

| Caso | h puesto | h_det | PF, mediana | PL, mediana | Hay cargo | No resuelto | Aviso |
|---|---|---|---|---|---|---|---|
| E1, P correcta | 0 | 0,011 | 0,000 | 0,000 | 0 | 20 | 0 |
| E2, P correcta | 0,12 | 0,017 | 0,117 | 0,113 | 20 | 0 | 6 |
| E3, P correcta | 0,04 | 0,014 | 0,039 | 0,039 | 18 | 2 | 0 |
| E4, prima de saltos | 0 | 0,012 | 0,018 | 0,000 | 0 | 20 | 0 |
| E5, prima de saltos | 0,12 | 0,018 | 0,209 | 0,114 | 20 | 0 | 20 |
| E6, P sin saltos | 0 | 0,035 | 0,000 | 0,000 | 0 | 20 | 0 |
| E7, P sin saltos | 0,12 | 0,037 | 0,135 | 0,111 | 20 | 0 | 14 |
| E8, una cotización por plazo | 0,12 | infinito | – | – | 0 | – | – |
| E9, Black–Scholes | 0 | 0,027 | 0,000 | 0,000 | 0 | 20 | 0 |

- **Exigir dos lecturas es lo que evita inventar.** En E4, PF sola habría dicho «hay cargo» en 18 de 20.
- **Defecto del diseño: «no hay cargo material» era inalcanzable.** El límite superior de PL es ĥ + 1,645 · 0,0151 = ĥ + 0,025, mayor que 0,02 aunque ĥ sea 0. Por eso los cuatro mercados sin cargo salen siempre «no resuelto». No se validó la salida; solo se sabe que no se declara un cargo falso.
- **h_det es optimista para la etapa completa.** Se calcula con la lectura PF. La dispersión de PL es mayor (0,015 contra 0,009), y con ella el mínimo detectable sube a cerca de 0,037. Coincide con la detección de 18/20 en h = 0,04.
- E9: PL deja algún parámetro en el borde en 13 de 20 semillas, porque sin saltos μ no está identificado. ĥ no se ve afectado.
- E6 y E7 cubren el caso conjunto de P sin saltos: PL recupera 0,111.

**Exploratorio, visto después.** En E4 a E7 el error de ajuste de PF es entre 2 y más de 20 veces el del caso correcto (costo 112 a 1.256 contra 59). El aviso solo miraba el ajuste de PL. Usar el de PF exigiría un diseño y semillas nuevas; no se cambia la regla.
