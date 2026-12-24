# G2 · Diseño: ¿sobrevive ĥ a la incertidumbre de P?

Escrito: 2026-12-13, antes de correr nada. Línea: superficie implícita de capital de cola. Corrido el 16-12 y reproducido el 23-12.

## Pregunta
G1 mostró que estimar P (GJR-GARCH) con 10 años de historia deja ~0,3–0,4 pts de volatilidad de error en la superficie, del orden del efecto de capital. G2 decide si vale la pena ir a datos reales: con P estimado y su incertidumbre propagada, ¿el conjunto de valores de ĥ compatibles con la historia es informativo?

## Mundo sintético
- P verdadero: GJR-GARCH(1,1) diario como G1 (ω 2e-6, α 0,02, γ 0,15, β 0,88; innovaciones t(7) de un pool fijo de 10⁶; compensación martingala condicional exacta; r = 3%).
- Mercado con capital: E^P[H] verdadero (MC, 400 000 trayectorias) + h·T·Cap*_true con h = 0,12, Cap*_true con el P verdadero en una corrida de alta precisión (8 000 ajuste del LP, 60 000 prueba).
- Mercado nulo (compañero): el mismo con h = 0.
- Malla: la de siempre (5 vencimientos × 8 strikes OTM, 40 opciones), Δt = 1/252.
- Tamaño de la señal: antes de calibrar se reporta la diferencia en volatilidad implícita entre el mercado con capital y el nulo, por opción. Es un dato del diseño, no un resultado.

## Método
1. Historia de 10 años (2 520 días) y de 30 años (7 560 días), por semilla.
2. Estimar GJR-GARCH-t por máxima verosimilitud (arch); residuos estandarizados = pool FHS; h₀ = pronóstico a un paso.
3. Incertidumbre de P: B = 10 vectores de parámetros muestreados de la normal asintótica del estimador (covarianza de arch), restringidos a la región estacionaria. Para cada vector: paths FHS con los mismos sorteos, calibración conjunta (c, h) como en validate_tail_capital.py (E[H] por HMC con base 1-D, que es insesgada bajo martingala; Cap* por LP de ES con base constante + deltas BS a 12/20/32% + delta a la volatilidad condicional del momento; spline en c; proyección de variables; h ≥ 0).
4. Conjunto de ĥ por semilla: [q5, q95] de los B valores. Se reporta también el ĥ con los parámetros puntuales.
5. Piso de referencia (oráculo, una vez por semilla): misma calibración con el P verdadero.

Semillas: 5 por longitud de historia y por mercado. Presupuesto: ~100 calibraciones con capital, del orden de 2 horas en 2 núcleos.

## Reglas de decisión (fijadas ahora)
Por longitud de historia (10 y 30 años), mercado con h = 0,12:
- **Informativo** si en al menos 4 de 5 semillas el conjunto [q5, q95] excluye 0 (q5 > 0) y su ancho es < 0,10.
- **Cobertura:** el valor verdadero 0,12 cae dentro del conjunto en al menos 4 de 5 semillas; si no, el conjunto está sesgado y se marca, aunque sea angosto.
Mercado nulo (h = 0):
- **Falsos positivos:** el conjunto excluye 0 en a lo más 1 de 5 semillas.

Lectura:
- Informativo, con cobertura y sin falsos positivos con 10 años → ir a datos reales con la historia estándar.
- Solo con 30 años → ir a datos reales exigiendo historia larga, declarado en el pre-registro.
- Ninguno → el artículo queda como teoría + validación sintética, y el uso práctico se define condicional al P de la mesa ("dado tu modelo de riesgo, qué cargo implica el mercado"). Resultado publicable; no se buscan especificaciones alternativas de P para rescatarlo.

## Lo que no se hace
- No se cambia el umbral de ancho (0,10), el número de semillas ni B después de ver resultados. Si se cambia algo, va como enmienda fechada antes de re-correr.
- No se agregan familias de P para mejorar el resultado.
- Divulgación: especificaciones evaluadas (2 longitudes × 2 mercados × 1 familia) y número de calibraciones.

## Limitaciones conocidas
- Una sola familia de P (la verdadera es GJR): G2 mide error de estimación, no error de especificación (eso fue V2b).
- La incertidumbre de parámetros por normal asintótica puede subestimar la de colas; el pool FHS no se remuestrea entre vectores de parámetros.
- Sin prima de riesgo de saltos.

## Resultado (16-12; reproducido 23-12; sim/results_g2_verdict.csv)
No informativo en ninguna longitud. 10 años: informativo 0/5, cobertura 2/5, falsos positivos 3/5, ancho mediano 0,36 (0,37 en la corrida del 16-12). 30 años: 0/5, 5/5, 1/5, ancho 0,15. Con el P verdadero, ĥ mediana 0,119. Rige la rama "ninguno". Decisiones de implementación no fijadas por el diseño: en el encabezado de sim/g2_p_uncertainty.py, escritas antes de correr.
