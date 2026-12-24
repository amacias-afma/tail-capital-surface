# V4 · Diseño: ¿se separa el capital de una prima de saltos?

Escrito: 2026-12-15, antes de conocer el resultado de G2. Estado: **archivado sin correr** (se corría solo si G2 resultaba informativo; G2 no lo fue, y V4 no se usa para rescatar la línea).

## Pregunta
V3c mostró que, sin un término de prima, ĥ = capital + prima (confusión aditiva). V4 pregunta si agregar al ajuste una prima de saltos explícita permite recuperar el h verdadero.

## Etapas
- **V4a (P conocido, Merton):** aísla la identificación capital/prima sin error de estimación de P.
- **V4b (P GJR-GARCH estimado, con estructura temporal σ(T)):** solo si V4a pasa. Su diseño se fija por escrito después de V4a y antes de correr V4b.

## V4a · Mundo sintético
- P: Merton σ 0,15, λ_J 0,5, μ_J −0,12, δ_J 0,10.
- Tres mercados, misma malla (5 vencimientos × 8 strikes OTM):
  1. **Mixto:** precio Merton bajo Q con prima moderada (λ_Q 0,75, μ_Q −0,14, δ_Q 0,11) + 0,12·T·Cap*_true.
  2. **Prima pura:** el mismo Q, h = 0.
  3. **Capital puro:** precio Merton bajo P + 0,12·T·Cap*_true.

## V4a · Método
Precio del método: C_i(θ, h) = E^{Q_θ}[H_i] + h·T_i·Cap*_i(σ), con
- Q_θ: Merton con difusión σ y parámetros de prima libres (λ_Q, μ_Q); δ_Q fijo en δ_P (0,10). Supuesto declarado: la prima mueve intensidad y media del salto, no su dispersión. Como el Q verdadero tiene δ_Q = 0,11, la forma de la prima del método queda levemente mal especificada a propósito.
- E^{Q_θ}[H] por la fórmula en serie de Merton (exacta).
- Cap*(σ) bajo P (forma de saltos de P fija), por LP de ES con medición fuera de muestra, interpolado en σ.
- Ajuste: h en forma cerrada (proyección de variables, h ≥ 0); (σ, λ_Q, μ_Q) por Nelder–Mead sobre el objetivo perfilado, desde (σ₀, λ_P, μ_P), con cotas λ_Q ∈ [0, 3], μ_Q ∈ [−0,5; 0], σ ∈ [0,5; 1,2]·σ₀. Pesos 1/vega².
- Diagnósticos: matriz de correlación ponderada de las columnas del jacobiano (σ, λ_Q, μ_Q, h) en el óptimo; número de condición; marca de borde por parámetro.
- 10 semillas por mercado.

## V4a · Reglas (fijadas el 15-12)
- **No identificado** si en la mediana de semillas |corr(J_h, J_λQ)| o |corr(J_h, J_μQ)| > 0,98, o el número de condición > 10⁶. En ese caso no se lee ĥ.
- **Mixto (recuperación):** mediana |ĥ − 0,12| < 0,03 e IQR(ĥ) < 0,04.
- **Prima pura (sin capital falso):** ĥ ≤ 0,02 en al menos 8 de 10 semillas.
- **Capital puro (sin prima falsa):** mediana |ĥ − 0,12| < 0,03; se reportan λ̂_Q y μ̂_Q.
- Veredicto V4a: **pasa** si se cumplen las tres reglas y no hay "no identificado"; **falla** en otro caso.

## Consecuencias
- Pasa → fijar V4b y luego el pre-registro empírico con el término de prima incluido.
- Falla → ĥ queda como capital + prima. Publicable; no se prueban parametrizaciones alternativas de la prima para rescatarlo.

## Limitaciones
- La prima tiene la misma familia que P (Merton); una prima de otra forma no está cubierta.
- δ_Q fijo es un supuesto; si se libera, se fija como documento fechado antes de correr.
