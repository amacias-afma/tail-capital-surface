# Arbitraje en frío — tail_capital_formulation.tex (borrador del 12-12-2026)
Rol: Risk / Replication Referee. Revisión de solo lectura; no se modificó ningún archivo. 15-12-2026.

## Verificación de números (recalculados con pandas desde sim/results_*.csv)
Todos los números de las tablas y del texto de results_validation.tex se reproducen exactamente:
- V1: error de σ̂ +0.003 (IQR 0.045); ĥ 0.0028 (IQR 0.0067); corr 0.896; I_h 0.063; RMSE 0.051; ĥ≤0.01 en 9/10; mediana |err σ| 0.018.
- V2: −0.013 (0.097); ĥ 0.1247 (0.0041); 0.807; 1.376; 0.095; |ĥ−0.12| 0.0047; |err σ| 0.036.
- V2b: +1.835 (0.013); ĥ 1.2494 (0.0140); 0.949; 0.024; 2.278 (5 seeds).
- V3: σ̂ 0.1740, ĥ 0.2135, RMSE 2.72, banda 10/10, ratio 10.50. V3b: 0.1595, 0.0773, 1.22, 5/5, 3.53.
- V3c: ĥ 0.2034, IQR 0.0047, sesgo +0.0834, 0.12+ĥ_V3b = 0.1973, RMSE 1.11, 10/10, σ̂ 0.1583.
No trazables a un CSV: los tiempos de §"Cost" (2 s, 0.25 s, 1–2 min); "validated on 6 December 2026" (§twovol; existe results_hmc_replicates_bs_main.csv pero no se cita). La banda [0.97, 2.17] es aritmética y es correcta. `results_validate_capital_market_V2.csv` (insumo de V3c) no lo genera ningún script; su cap_true es idéntico a `results_validate_capital_market.csv` (diferencia máxima 0.0), así que es una copia manual: hay una brecha de procedencia, no un error numérico.

## Hallazgos (ordenados por severidad)

### F1. FATAL. Validación prerregistrada fallida y no reportada (G1)
- Dónde: Protocolo, paso 2 (l.196: "filtered historical simulation"); Stage 0a (l.231); Status (l.37: "two validations").
- Defecto: `g1_gjr_fhs.py` prerregistró (13-12) una mediana de IV RMSE < 0.15 vol pts para la infraestructura FHS de P. Resultado (results_g1_gjr_fhs_a/b.csv, 10 seeds): mediana **0.71** vol pts (rango 0.38–1.42). Criterio **no cumplido**. Incluso el oráculo con parámetros verdaderos (results_g1_oracle_partial.csv) da 0.13–0.23 (O2) y hasta 0.55 (O1). El paper no lo menciona.
- Escenario de falla: el error de precio de P con h=0 (0.71 vol pts) es mayor que la señal de capital en el h_min=0.02 prerregistrado. A h=0.12 la señal en el mercado de V2 va de 0.38 a 4.63 vol pts (mediana por maturity 0.52 en 1M y 3.88 en 2Y); a h=0.02 eso escala a ≈0.06–0.77. Con P estimado, ĥ absorbe el error de P, que es exactamente el mecanismo de V2b. Omitir un resultado nulo o negativo prerregistrado es reporte selectivo.
- Corrección: reportar G1 completo en §validation, con su criterio y el veredicto "no cumplido". Restringir todo el protocolo a "P conocido" hasta que G1/G2 pasen. Contarlo en los dos enteros.

### F2. FATAL. La lectura "implied capital charge" no está identificada frente a primas de riesgo, y el único discriminador no es factible
- Dónde: Abstract ("Inverting market quotes yields an implied capital charge"); l.26 de results_validation.tex ("the band test … carries the identification"); Remark l.184–190.
- Defecto: (a) V3c muestra que ĥ = capital + prima (aditivo). (b) En V3 el test de banda usa la densidad analítica de Q (`band_check`, `merton_density(..., q[...])`), es decir, el **oráculo**. V3c etiqueta ese mismo cálculo como oráculo "no observable" (docstring de v3c_mixed.py: no se puede reconstruir desde 8 strikes por maturity). La misma limitación aplica a V3, pero allí se presenta como evidencia. (c) Nunca se midió el tamaño del test: no se corrió el test de banda en un mercado de capital puro (V2). (d) En la propia superficie de capital puro de V2 (results_validate_capital_market.csv, T=1M), el cociente discreto de Breeden–Litzenberger es Cap''/E'' = −1.177 (K≈92.5) y −1.044 (K≈102.5). La banda inferior q/p ≥ 1−λ equivale a Cap''/p ≥ −1 **para todo λ**, así que el mercado sin prima viola la banda inferior. Ese margen está dentro del error MC (≈±0.5 en el cociente), pero muestra que el mercado verdadero queda en el borde: cualquier ruido produce un falso "premium detected".
- Además, el Remark aplica la banda a la densidad implícita del mercado, q = C''. Eso supone que una sola Q ∈ 𝒬_λ precia todos los strikes. Bajo Prop. 5 cada strike tiene su maximizador Q*_K. Si el maximizador cambia de vértice del politopo, C = max_v E^{Q_v}[H_K] tiene quiebres, y C'' no es la densidad de ningún elemento de 𝒬_λ. La implicancia "dual ⇒ banda sobre C''" no está demostrada.
- Corrección: el abstract y la lectura deben decir "cargo implícito = capital + primas no modeladas; cota superior solo bajo primas que suben precios". Hay que demostrar o restringir el Remark (vale solo si existe una Q común) y correr el test de banda con q extraída de las cotizaciones, sobre V2 (tamaño) y V3 (potencia), antes de afirmar que identifica algo.

### M1. MAYOR. "Real-world P" vs escenarios martingala: el Supuesto A falla con cualquier prima de equity realista
- Dónde: Abstract ("free of static arbitrage in strike for any real-world dynamics"); l.41; Prop. 2; Protocolo paso 4 (l.198); Step 2 (drift r).
- Defecto: toda la parte computable (Prop. 2, λ̂ en forma cerrada, calibración) exige E^P[G]=0, es decir, un P con drift r. Ese P ya es una medida de valoración con forma histórica, no el "real-world".
- Contraejemplo: con P real, μ−r = 6%, σ = 20%, buy-and-hold y Φ ∋ a₀ (un cono, como en Step 4), el Supuesto A exige hT ≥ E[G]/D ≈ (μ−r)T/(2.338·σ√T). Con h = 12%, eso falla para todo T < ((μ−r)/(2.338σh))² ≈ 1.14 años. En 1M: λ = 0.01 < 0.037. Entonces C ≡ −∞ (Remark l.86) en 1M, 3M, 6M y 1Y.
- Corrección: declarar que P es "historical shape, martingale-corrected (risk-neutral drift)" y dar la regla de corrección (shift de media vs Esscher; ĥ depende de ella). Eliminar "for any real-world dynamics" o acotarlo a "bajo el Supuesto A".

### M2. MAYOR. El teorema de no arbitraje no se transfiere a los precios computados
- Dónde: Thm. 1 (l.123–135) vs Step 4 (l.268–280); Abstract.
- Defecto: la convexidad y la monotonicidad usan un Φ **común** a todos los K. La familia implementada depende del strike (Δ^BS(·; K_i, s_j)), así que φ_θ = θφ₁ + (1−θ)φ₂ ∉ Φ_{K_θ}. Además, Cap̂ se mide out-of-sample (no es un ínfimo) y se interpola con splines en σ. Open question 2 reconoce este problema para el ancla, pero aplica igual a la familia implementada.
- Contraejemplo (datos propios, results_validate_capital_market.csv, T=1M): C = E[H] + λ·cap_true tiene segundas diferencias **negativas** en K = 90/92.5/95 (−0.0076) y 100/102.5/105 (−0.0086) con λ = 1. Ese λ está dentro del dominio [0,1] del teorema, así que hay arbitraje de butterfly. La convexidad discreta se rompe desde λ ≈ 0.85 en 1M, 1.03 en 3M y 1.25 en 6M. Con el λ realista (0.01) no hay violación.
- Corrección: usar una familia de cobertura independiente de K (base común para todos los strikes de una maturity), o declarar que el Thm. 1 aplica a la superficie exacta y no a la estimada, y agregar un chequeo de arbitraje sobre la superficie ajustada en el paso 6.

### M3. MAYOR. Diseño de validación con ventajas de oráculo y sin ruido de cotización
- Dónde: §validation, V1/V2; criterio IV RMSE > 0.25 en V3/V3c.
- Defecto: (a) En V2 el Cap*_true del mercado usa la misma familia, el mismo α, el mismo NTRAIN = 8000 y el mismo estimador LP out-of-sample. El sesgo de sobreajuste del LP (Cap̂_OOS ≥ Cap*) se cancela por construcción, y el paper solo admite que "tests the estimator". (b) En V1 la base de cobertura incluye la delta BS con σ = 0.20, la verdadera. (c) Ninguna validación agrega ruido bid-ask a las cotizaciones. El RMSE de V2 (0.095) es ruido MC puro. El umbral de 0.25 vol pts que "flagea" mercados no está calibrado contra un ruido realista (0.5–2 vol pts en las alas): en datos reales flagearía todo. (d) La forma de saltos está fija en la verdad en V2/V3/V3c.
- Corrección: V2' con Cap*_true computado con otra familia y LP in-sample de alta precisión; cotizaciones con ruido proporcional al spread; base de V1 sin la vol verdadera; el gate de RMSE expresado en unidades de s².

### M4. MAYOR. Stage 0: forking paths y una afirmación de independencia falsa
- Dónde: l.232 ("These depend on P, the grid and the weights, not on any charge contained in the quotes"); l.240.
- Defecto: σ̂₀ se ajusta a cotizaciones que contienen el cargo, y w_i = vega(σ^mkt_i)^{−2} usa la IV de cotización. I_h y ρ_{σh} dependen entonces del cargo. Los umbrales se "proponen para prerregistro" después de V1–V3c, y el umbral de I_h se "calibra en los casos sintéticos" ya vistos: eso es un forking path explícito. Stage 0 (Δ, el set de ĥ, la materialidad) no se corrió en ninguna validación: no hay ninguna columna Δ en los CSV. La rama "not identified" nunca se ejercitó, porque corr = 0.81–0.95 queda siempre bajo el umbral de 0.98.
- Corrección: fijar todos los umbrales (incluido I_h) en un documento fechado **antes** de una corrida nueva con seeds frescas, y corregir la frase de l.232. Correr Stage 0 sobre V1/V2/V2b/V3.

### M5. MAYOR. Faltan divulgaciones obligatorias
- Dónde: todo el paper.
- Defecto: no aparecen los dos enteros (especificaciones evaluadas y evaluaciones del test set). No se divulgan las enmiendas: el intervalo de σ ampliado de [0.8,1.2] a [0.5,1.2] tras corridas parciales abortadas de V3 (sim/aborted/), ni dt 1/104 → 1/120 (CSVs `*_dt104_buggy`). V2b y V3b usan 5 seeds (< 10 requeridas), y la mediana de V3b de 5 seeds entra en el criterio de aditividad de V3c. V3/V3b reportan medianas sin IQR. V1/V2 no registran el flag at_bound que exige §Step 5.
- Corrección: agregar una tabla de proceso (fecha de prerregistro, enmiendas, corridas abortadas, seeds) y los dos enteros. Llevar V2b/V3b a 10 seeds y reportar el IQR en todas las tablas.

### M6. MAYOR. La lectura del método no se puede falsar
- Dónde: Reading (l.342); results_validation.tex l.26 y l.29.
- Defecto: un ĥ implausible con mal ajuste se atribuye a "misspecified P, not a rejection of the capital reading" (V2b). Un ĥ plausible con mal ajuste se atribuye a la prima (V3). Ningún resultado rechaza la teoría de capital. H1 (λ̂ plano en K) no tiene una regla de rechazo cuantitativa.
- Corrección: prerregistrar criterios de muerte, por ejemplo: rechazar H1 si la pendiente de λ̂_K en K difiere de 0 con un test de nivel declarado, con P aprobado en Stage 0a.

### M7. MAYOR. La afirmación "ĥ bounds the cost of capital from above" no es general
- Dónde: results_validation.tex l.29.
- Defecto: vale solo para una prima que sube precios (crash premium). Una prima que baja precios (por ejemplo, en el ala derecha o una prima de varianza negativa) sesga ĥ hacia abajo. Además, Cap̂ con una familia restringida es ≥ Cap* sobre Φ completo, lo que sesga ĥ hacia abajo. Ninguna de las dos direcciones de cota está garantizada.
- Corrección: reemplazar por "en V3c (prima de cola que encarece), ĥ sobreestima h en +0.083".

### M8. MAYOR. Novedad sobredeclarada y literatura previa ausente
- Dónde: Abstract (precio dual, banda); Def. 1; lectura λ = hT.
- Defecto: el precio C = inf_φ ρ(H − G) con ρ convexo/OCE (CVaR y mezclas media-CVaR) es el precio de indiferencia de deep hedging (Buehler–Gonon–Teichmann–Wood 2019) y del hedging con medidas de riesgo convexas (Föllmer–Schied; Xu 2006; Barrieu–El Karoui). La banda 1−λ ≤ dQ/dP ≤ 1−λ+λ/(1−α) es la envolvente de riesgo estándar de la mezcla E/ES. La lectura de costo de capital × horizonte es la de KVA (Green–Kenyon–Dennis 2014; Albanese–Crépey) y del margen de riesgo CoC de Solvencia II. Nada de esto se cita. Todas estas referencias están [sin verificar por este revisor].
- Corrección: posicionar la contribución como "implied cost-of-capital surface + protocolo de identificación", citar y verificar lo anterior más Jaschke–Küchler 2001, y quitar el dual del abstract como resultado.

### m1. MENOR. Faltan hipótesis
- 1 ∈ Φ se necesita para Cap*_0 = 0 (l.118) y para C(K) ≤ X₀. Φ ± 1 ⊂ Φ junto con el Supuesto A se necesita para C(K) ≥ X₀ − e^{−rT}K.
- El Thm. 1 dice "no static arbitrage" pero solo cubre spreads y butterflies, no las cotas C ≤ X₀ ni la cota intrínseca.

### m2. MENOR. λ fuera del dominio sin restricción
- La calibración impone h ≥ 0 pero no h ≤ 1/T_max. V2b reporta ĥ = 1.25, es decir λ_2Y = 2.5, donde ρ_λ no es monótono y el Lemma 1/Thm. 1 no aplican.
- Corrección: imponer λ ≤ 1 o reportarlo como fuera de dominio.

### m3. MENOR. Atribución incorrecta en l.118
- "Cap*_K → 0 … (Theorem 1)": el Thm. 1 trata de C, no de Cap*. El argumento correcto es Cap*_K ≤ ES(H_K) → 0 (Remark l.164).

### m4. MENOR. El LP no minimiza lo que dice el paper
- `es_lp` minimiza ES in-sample, no ES − E. Bajo la medida empírica (no martingala), el LP explota el drift muestral. Prop. 2 vale solo en la población.
- Corrección: minimizar ES − media muestral o martingalizar empíricamente los paths.

### m5. MENOR. Ley nula de Δ (l.237)
- ½χ²₀ + ½χ²₁ supone w_i·s² igual a la varianza del ruido y errores independientes. CRN induce correlación entre opciones.
- "[q5, q95] sobre draws de P" no es un conjunto de confianza: ignora el ruido de cotización y MC, y está truncado en 0, así que "excludes 0" queda mal definido.
- Hay dos nociones de materialidad (h_min y medio spread) que no se reconcilian.

### m6. MENOR. Notación sobrecargada y objetos sin definir
- X designa el precio descontado, la pérdida genérica y el residual X_K. P designa la medida y la put. λ se usa junto a λ_J, y ρ_λ junto a ρ_{σh}.
- C(H) y C^bid se usan (Prop. 3, Prop. 5) antes de definirse: C^bid solo aparece dentro de la prueba de Prop. 5.

### m7. MENOR. Afirmación sin respaldo en Remark (iii) (l.164)
- "Cap*/vega varies little across strikes" no tiene respaldo. La corr observada (0.81–0.95) contradice "nearly collinear" respecto del umbral 0.98.

### m8. MENOR. Inconsistencias de fecha y conteo
- El borrador está fechado el 12-12, pero incluye V3c, corrido el 13-12.
- El abstract dice "two validations", pero hay seis casos (V1, V2, V2b, V3, V3b, V3c) más G1, que se omite.

## Lo que sí se sostiene
- Lemma 1: correcto, incluida la constante de Lipschitz (1−α)^{−1}, que es conservadora; la exacta es 1−λ+λ/(1−α).
- Prop. 1: correcta.
- Prop. 2: correcta, y la cobertura óptima es independiente de λ, pero solo bajo E^P[G] = 0.
- Prop. 3: correcta, y "bid ≤ ask" se sigue de la convexidad más la homogeneidad.
- Prop. 4: correcta, con constante Lipschitz 1/Cap*_K. Para ĥ es 1/(T·Cap*).
- Prop. 5: correcta en Ω finito con Φ lineal (Sion con Z compacto).
- TV(Q, P) ≤ λ y la banda [0.97, 2.17]: correctas.
- Thm. 1: correcto para un Φ común y convexo.
- Reglas de redacción: cumplidas. No se dice que se publiquen o liberen "models/frameworks/tools/systems" ("pricing model" en l.195 es descriptivo). La afiliación es solo AFMA Ingeniería SpA.

## Veredicto
Major revision, con veto de Risk sobre el abstract y la sección de lectura hasta que se remedien F1 y F2. Las matemáticas del Ω finito y del Φ común son correctas, y los números son trazables a los CSV. Pero el paper vende un "implied capital charge" que (i) su propia V3c muestra que no se separa de las primas, (ii) se apoya en un test de banda que solo se corrió con la densidad oráculo y cuyo tamaño nunca se midió, (iii) omite una validación prerregistrada fallida (G1: 0.71 vs 0.15 vol pts) que afecta directamente la viabilidad del protocolo con P estimado, y (iv) declara un no arbitraje que la superficie implementada viola dentro del dominio λ ≤ 1. Reducido a "metodología + validación con P conocido + identificación abierta", es publicable como working paper.

**Fatales: 2. Mayores: 8.**
