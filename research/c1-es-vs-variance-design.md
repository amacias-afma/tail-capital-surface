# C1 · Diseño: ¿el cargo ES se distingue del cargo varianza (Gârleanu–Pedersen–Poteshman)?

Escrito: 2026-12-16, antes de correr nada. Aprobado por el Lead y corrido el 16-12. Re-corrido con el estimador corregido el 16-12 y reproducido el 23-12 (ver remediation-run-c.md).

## Pregunta
La idea de que el precio incluye un pago por el riesgo que el dealer no puede cubrir ya está en Gârleanu, Pedersen & Poteshman (RFS 2009): allí el sobreprecio es proporcional a la varianza de la parte no cubrible. Nuestro cargo usa ES al 97,5 % del residuo. Antes de seguir estimando h hay que saber si las dos formas predicen superficies distinguibles. Si no, el aporte es interpretación + propiedades formales, y se dice así.

## Parte 1 · Comparación teórica
| | Varianza (GPP 2009, steelman) | Media–ES (nuestro) |
|---|---|---|
| Qué penaliza | Toda la dispersión del residuo | Solo el 2,5 % peor del residuo |
| Escala con el tamaño | Cuadrática: el cargo por unidad depende de la demanda neta | Lineal (coherente): el cargo por unidad no depende del tamaño |
| Datos necesarios | Posiciones / demanda neta de usuarios finales | Precios y P |
| Efecto cartera | Covarianzas entre las partes no cubribles | Subaditivo; precio por opción ignora la compensación |
| Simetría | Penaliza igual colas izquierda y derecha del residuo | Solo la cola de pérdida |
| Lectura | Aversión al riesgo del dealer | Capital regulatorio (ES 97,5 %, FRTB) × costo de capital |
| Puede explicar | Efectos de presión de demanda (cantidades) | No explica efectos de cantidad |
Las afirmaciones sobre GPP vienen del resumen (no leído en texto completo). La referencia a FRTB debe verificarse con la fuente regulatoria.

## Parte 2 · Comparación estructural con P conocido (sin estimar h)
Mundos:
- W1 Merton (σ 0,15, λ_J 0,5, μ_J −0,12, δ_J 0,10), Δt = 1/120.
- W2 GJR-GARCH-t (parámetros verdaderos, pool t(7), h0 = varianza incondicional), Δt = 1/252.
Malla: 5 vencimientos × 8 strikes OTM. r = 3 %.

Por opción y semilla:
- Paths: 8 000 de ajuste + 60 000 de prueba.
- Familia de cobertura común a ambos criterios: constante + deltas BS a 12/20/32 % (+ delta a la volatilidad condicional en W2).
- Cap*_K: LP de ES en ajuste; ES − media fuera de muestra. Var*_K: mínimos cuadrados en ajuste; varianza del residuo fuera de muestra.
- E[H]: fórmula de Merton (W1) o MC verdadero de 400 000 (W2).

Cargos:
- ES: h·T·Cap*_K con h = 0,12 (principal) y h = 0,02 (descriptivo).
- Varianza, forma principal (GPP, un período): κ·Var*_K. Variante declarada: κ·T·Var*_K.
- κ = mejor ajuste (mínimos cuadrados ponderados por 1/vega²) del cargo varianza al cargo ES.

Métrica: ΔIV_K = IV(E[H] + cargo ES) − IV(E[H] + κ̂·cargo varianza), en puntos de volatilidad. 10 semillas (50 000 + s).

## Regla de decisión (fijada antes de correr)
Por mundo y forma, h = 0,12: **distinguibles** si ≥ 10 de 40 opciones tienen |mediana ΔIV| > 0,10 pts y, en esas, IQR < |mediana|.

## Lo que no se hace
- No se cambia la familia de cobertura, α, h, las semillas ni el umbral después de ver resultados.
- No se agregan formas de cargo varianza adicionales para "ganar".

## Limitaciones conocidas
- Demanda de una sola opción: sin covarianzas entre opciones de GPP.
- Error MC del ES en alas profundas.
- Comparación de formas, no de verdad.

## Resultado de la corrida original (16-12, primer estimador; CSV no conservados)
| Mundo | Forma varianza | Opciones materiales (de 40) | Mediana de \|ΔIV\| | Veredicto |
|---|---|---|---|---|
| W1 Merton | κ·T·Var | 34 | 0,46 | Distinguibles |
| W1 Merton | κ·Var | 38 | 1,25 | Distinguibles |
| W2 GJR | κ·T·Var | 33 | 0,43 | Distinguibles |
| W2 GJR | κ·Var | 37 | 0,84 | Distinguibles |
Los números vigentes son los de la re-corrida con el estimador corregido (sim/results_cC1_verdict.csv).

## Advertencia de Risk
Steelman incompleto detectado después de correr: faltaba la forma con desviación estándar (C1b).
