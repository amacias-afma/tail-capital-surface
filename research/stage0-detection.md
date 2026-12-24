# Etapa 0 · ¿Hay capital que medir? (test de detección con tres salidas)

Escrito: 2026-12-15. Estado: diseño; umbrales aprobados por Álvaro el 15-12; validación sintética diseñada, no corrida.

## Idea (Álvaro, 15-12)
Es la primera etapa del algoritmo. Con la malla de opciones en mano, antes de estimar h, probar H1/H2 o usar el resultado, se decide si el mercado contiene un cargo de capital detectable. Solo si lo hay se sigue con las etapas siguientes.

## Tres salidas
| Salida | Condición | Qué sigue |
|---|---|---|
| Hay capital | Identificado, conjunto de ĥ excluye 0 (test rechaza h = 0) y efecto material | Etapas siguientes: estimar h, H1 (λ̂ plana), H2 (h plausible), aplicaciones |
| No hay capital material | Identificado y conjunto de ĥ entero bajo h_min | Parar: el mercado no cobra capital detectable bajo ese P. Resultado publicable |
| No identificado | Información sobre h bajo el umbral o colinealidad σ–h sobre el umbral | No se concluye nada sobre el capital; se reporta como tal |

"No encontré capital" no es lo mismo que "no hay capital": la segunda exige identificación y una cota superior baja.

## Orden dentro de la etapa 0 (para no mirar ĥ antes de decidir si se puede mirar)
0a. **Compuertas previas:** malla sin arbitraje estático; forward de paridad; P pasa backtests fuera de muestra (PIT, Kupiec/Christoffersen al 97,5 %, backtest de ES).
0b. **Identificación, sin mirar ĥ:** calibrar σ con h = 0 (σ̂₀); calcular la información I_h = Σ w (T·Cap*)² y la correlación ponderada entre las columnas del jacobiano de σ y de h. Si no pasan los umbrales → "No identificado" y se detiene. (Nota de la revisión del 16-12: σ̂₀ y los pesos salen de las cotizaciones, así que estos números no son del todo independientes del cargo.)
0c. **Detección:** solo si 0b pasa, calibrar (σ, h) y calcular:
   - Estadístico Δ = [L(h = 0) − L(ĥ)] / ruido, con L la suma ponderada de errores al cuadrado y el ruido desde el spread bid–ask y el error de Monte Carlo.
   - Distribución nula por simulación: mercados con h = 0 generados bajo el P estimado, incluyendo la incertidumbre de parámetros de P (como en G2), recalibrados con los mismos pasos → p-valor de Δ. (La referencia analítica ½χ²₀ + ½χ²₁ quedó descartada el 16-12: los errores entre opciones están correlacionados.)
   - Conjunto de ĥ: [q5, q95] sobre la incertidumbre de P (G2).
0d. **Materialidad:** aun con rechazo, el cargo debe mover la superficie en al menos medio spread bid–ask en volatilidad en alguna zona.

## Umbrales (aprobados por Álvaro, 15-12)
- h_min = 0,02 anual.
- Materialidad: medio spread bid–ask en volatilidad (en sintético, sin spread: 0,10 pts de volatilidad).
- Correlación máxima σ–h: 0,98.
- Nivel del test: 5 %.
- Información mínima I_h,min = 0,30. Fijado conociendo los valores de V1 (0,063) y V2 (1,38) con el primer estimador; por eso la validación usa semillas nuevas y casos no usados para fijarlo. (Con el estimador corregido I_h vale 0,14 en V1 y 1,24 en V2.)

## Validación en sintético (diseño fijado 15-12, no corrida)
Casos, 10 semillas nuevas cada uno (semillas 20000+), misma malla; distribución nula de Δ por simulación con 20 mercados h = 0 por caso:
| Caso | Mercado | Salida esperada |
|---|---|---|
| E1 | BS 20 %, h = 0 (como V1) | "No identificado" (I_h bajo) en ≥ 8/10 |
| E2 | Merton + h = 0,12 (como V2) | "Hay capital" en ≥ 8/10 |
| E3 | Merton sin capital (P = Q, h = 0) | "No hay capital material" o "no identificado" en ≥ 8/10; "hay capital" en ≤ 1/10 |
| E4 | Prima pura | Se reporta; se espera "hay capital" (la etapa 0 detecta un cargo, no lo atribuye) |
Veredicto: la etapa 0 queda validada si E1, E2 y E3 cumplen. E4 documenta el límite conocido. Pendiente al correrla: usar el estimador corregido (sim/tc_run_c.py), declarado como enmienda antes de correr.

## Límite conocido
Rechazar h = 0 detecta un cargo pero no prueba que sea capital y no prima.
