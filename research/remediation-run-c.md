# Re-corrida C · enmienda pre-registrada tras los referees

Escrita: 2026-12-16 17:00, antes de correr. Aprobada por el Lead. Corrida el 16-12 y reproducida con las mismas semillas el 23-12. Origen: triage de dos reportes de referees y una revisión en frío (ver ../reviews/).

## Cambios de método (todos fijados antes de correr)
1. Fair value por HMC con validación cruzada (2 mitades): coeficientes ajustados en una mitad, payoff cubierto promediado en la otra, mitades intercambiadas. El estimador anterior sesgaba −0,064 pts en Merton (diagnóstico B1).
2. Familia de cobertura común por vencimiento: constante + deltas BS σ = 20 % en cuatro strikes ancla F_T·exp(z·0,2√T), z ∈ {−2, −1, 0, 1}, + deltas BS en el ATM forward con σ = 12 % y 32 % (7 funciones); en GJR se agrega la delta en el ATM forward con la volatilidad condicional.
3. LP del capital minimiza ES − media muestral.
4. ES fuera de muestra por la fórmula Rockafellar–Uryasev.
5. h ≤ 1/T_max = 0,5 (λ ≤ 1).
6. Chequeo de arbitraje estático de la superficie computada (implementado con tolerancia 0).
7. Sin corrección martingala empírica (propuesta en el triage y retirada antes de correr: solo anula la media de coberturas constantes).
8. Sin bootstrap separado: la dispersión entre semillas incluye el error de numerador y denominador.
9. Spline de Cap* en σ se mantiene (diagnóstico B2: error máx. 0,013 pts).
Código: sim/tc_run_c.py; semillas 80 000 + s (V) y 81 000 + s (cargos).

## Corridas y criterios
Criterios idénticos a los del 12-12: V1 mediana |σ̂ − 0,20| < 0,05 pts y ĥ ≤ 0,01 en ≥ 8/10; V2 mediana |ĥ − 0,12| < 0,02, IQR < 0,03, mediana |σ̂ − 0,15| < 0,10 pts. V2b descriptivo (10 semillas). V2-Esscher nueva y descriptiva: mercado bajo la regla Esscher, calibración con la regla de drift. Comparación de cargos (C1/C1b) re-corrida con la familia nueva y las cuatro formas rivales, misma regla.

## Lo que no se hace
- No se cambian criterios, umbrales, α, h verdadero, malla ni número de semillas después de ver resultados.
- Si V1 o V2 dejan de cumplir con el método corregido, se reporta así; no se vuelve al método anterior.

## Resultados (sim/results_c_*.csv, sim/results_cC1_verdict.csv; 10 semillas cada uno)
| Caso | σ̂ mediana (IQR) | ĥ mediana (IQR) | IV RMSE | Criterio |
|---|---|---|---|---|
| V1 | 0,1999 (0,0003) | 0,0010 (0,0020) | 0,04 | CUMPLE: ĥ ≤ 0,01 en 10/10 |
| V2 | 0,1504 (0,0010) | 0,1199 (0,0016) | 0,11 | CUMPLE |
| V2b | 0,1809 (0,0012) | 0,4755 (0,0276) | 2,29 | descriptivo |
| V2E | 0,1545 (0,0011) | 0,1601 (0,0037) | 0,51 | descriptivo: la regla mueve ĥ +0,040 |
- 0 violaciones de arbitraje estático en las 40 superficies ajustadas; ningún estimado en cota.
- Cargos: vs κ·T·Var 36/40 (Merton) y 37/40 (GJR); vs κ·T·σ 26/40 y 26/40, mediana |ΔIV| 0,13 y 0,17 pts; con h = 0,02 vs κ·T·σ 6/40 y 11/40.

## Lectura
Con el estimador corregido la recuperación con P conocido es prácticamente exacta y el nulo no inventa cargo. V2E muestra que la regla de corrección martingala es parte de la medida de referencia: un cambio de regla produce un sesgo de un tercio del cargo.
