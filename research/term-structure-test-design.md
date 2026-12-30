# σ único contra σ por vencimiento en un mercado con volatilidad variable · diseño

Escrito: 24-12-2026, antes de correr. Estado: **aprobado por Álvaro y corrido el 24-12-2026, sin cambios al diseño.** Pedido de Álvaro, para responder la objeción de que el artículo usa un solo σ.

## Preguntas
1. Si la volatilidad cambia con el plazo, ¿cuánto se equivoca ĥ con un σ único?
2. ¿Lo corrige usar un σ_T por vencimiento, y a qué costo en dispersión?

## Mercados
Merton con λ_J 0,5, μ_J −0,12, δ_J 0,10, corrección por deriva y cargo h = 0,12. Solo cambia la volatilidad de la difusión, determinista y constante por tramos entre vencimientos. σ_T es la raíz de la varianza media hasta T.

| Mercado | σ_T a 1 mes, 3 meses, 6 meses, 1 año, 2 años |
|---|---|
| Control | 0,15 en todos |
| Creciente | 0,12; 0,13; 0,14; 0,15; 0,16 |
| Decreciente | 0,18; 0,17; 0,16; 0,15; 0,14 |

En los tres, σ_T² T es creciente. Valor justo por fórmula (solo depende de σ_T). Capital del mercado simulado con la curva verdadera, 60.000 trayectorias de prueba.

## Lecturas
- **R1:** un σ para toda la malla y un h (la del artículo).
- **R2:** un σ_T por vencimiento y un h. Dado h, se resuelve plazo por plazo.

Ambas con los saltos correctos. 20.000 trayectorias, 8.000 de ajuste, familia común, ajuste cruzado, 0 ≤ h ≤ 0,5. Malla fija de σ, igual para todos los casos y sin usar la verdad: valor justo de 0,10 a 0,24 en pasos de 0,005; capital en pasos de 0,02; interpolación con spline cúbico. 10 semillas: 94.000 + s.

En R2 el capital de cada plazo se calcula con volatilidad constante σ_T, no con la curva completa. Es una aproximación y su efecto queda dentro del error medido.

## Reglas (fijadas antes de correr)
Las mismas de V2:
- **Recupera:** mediana de |ĥ − 0,12| < 0,02 y rango intercuartil de ĥ < 0,03.
- El control debe recuperar con R1. Si no, la prueba no se interpreta.
- **El σ único es un problema** si R1 no recupera en alguno de los otros dos mercados.
- **R2 lo resuelve** si recupera en los tres.
Se reporta también el error de ajuste y σ̂_T contra el verdadero. Si R2 no recupera, se dice; no se agregan suavizados ni otras curvas para rescatarlo.

## Resultado (24-12; medianas de 10 semillas, desde ../sim/results_term_verdict.csv)
| Mercado | Lectura | ĥ | Mediana de abs(ĥ − 0,12) | RIC de ĥ | Recupera | Error de ajuste (pts) |
|---|---|---|---|---|---|---|
| Control | R1 | 0,1199 | 0,0018 | 0,0038 | sí | 0,11 |
| Control | R2 | 0,1150 | 0,0090 | 0,0156 | sí | 0,09 |
| Creciente | R1 | 0,2165 | 0,0965 | 0,0040 | **no** | 0,59 |
| Creciente | R2 | 0,1165 | 0,0095 | 0,0158 | sí | 0,10 |
| Decreciente | R1 | 0,0296 | 0,0904 | 0,0024 | **no** | 0,53 |
| Decreciente | R2 | 0,1120 | 0,0080 | 0,0146 | sí | 0,09 |

Ningún σ̂ ni ĥ quedó en un borde.

**Veredicto por las reglas:** el control recupera con R1, así que la prueba se interpreta. El σ único es un problema. R2 lo resuelve en los tres mercados.
Notas: las 10 semillas de la mesa son las mismas en los tres mercados, así que los resultados entre mercados no son independientes. La semilla del capital de mercado (424243, la de V2) no estaba en el diseño y se fijó al escribir el código, antes de correr.
Código: `../sim/term_structure_test.py`; salidas `../sim/results_term_*.csv`.

## Divulgación
3 mercados × 2 lecturas = 6 especificaciones, 60 calibraciones. Sin datos de mercado.
