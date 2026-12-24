# C1b · Diseño: ¿el cargo ES se distingue de un cargo por desviación estándar?

Escrito: 2026-12-16 10:05, antes de correr. Aprobado por el Lead. Corrido el 16-12.

Motivo: en C1 faltó el rival steelman más fuerte. Un cargo proporcional a la desviación estándar del residuo es positivamente homogéneo como el ES (tipo Sharpe / good-deal). C1 no se reinterpreta.

## Igual que C1
Mundos W1 (Merton) y W2 (GJR-GARCH-t), malla 5 × 8, familia de cobertura común, 8 000 ajuste + 60 000 prueba, Cap*_K por LP de ES, Var*_K por mínimos cuadrados (σ_K = √Var*_K), h = 0,12 principal y 0,02 descriptivo, κ por mejor ajuste ponderado 1/vega², métrica ΔIV, 10 semillas.

## Distinto
- Formas del rival: **κ·T·σ_K** (principal) y **κ·σ_K** (variante).
- Semillas nuevas 60 000 + s. Se recalculan las formas de varianza como control de reproducibilidad de C1.

## Regla (idéntica a C1)
Por mundo y forma, h = 0,12: distinguibles si ≥ 10 de 40 opciones tienen |mediana ΔIV| > 0,10 pts y, en esas, IQR < |mediana|.
Lectura fijada: si con κ·T·σ no se distinguen en algún mundo, el aporte frente a medidas de dispersión homogéneas queda en interpretación y propiedades formales. No se buscan otras formas ni otro α para separar.

## Resultado de la corrida original (16-12, primer estimador; CSV no conservados)
| Mundo | Forma | Opciones materiales (de 40) | Mediana \|ΔIV\| |
|---|---|---|---|
| W1 Merton | κ·T·σ | 23 | 0,13 |
| W1 Merton | κ·σ | 36 | 1,21 |
| W2 GJR | κ·T·σ | 15 | 0,075 |
| W2 GJR | κ·σ | 39 | 0,86 |
Con h = 0,02 y κ·T·σ: 4/40 en ambos mundos.

## Lectura
Por la regla, distinguibles; pero frente a κ·T·σ la diferencia es del orden de la materialidad sintética y menor que el medio spread típico en alas. En superficies, el cargo ES es casi observacionalmente equivalente a un cargo por desviación estándar con escala T. Los números vigentes son los de la re-corrida con el estimador corregido (26/40 y 26/40; sim/results_cC1_verdict.csv), con la misma lectura.
