# Uso (f): KVA a nivel de cartera · diseño escrito antes de correr

Escrito: 24-12-2026, antes de correr nada. Pedido de Álvaro: incorporar el capital valuation adjustment a la Sección 10 y darle más peso al efecto de cartera, porque da un número útil para la mesa y para riesgo.
Carácter: ilustración descriptiva, como los usos (b) y (c). Sin hipótesis ni regla de decisión. Se reporta lo que salga, también si la reducción es pequeña.

## Pregunta
¿Cuánto baja el capital de cola, y con él el KVA, si se calcula sobre la cartera y no opción por opción?

## Mundo (igual que uses_demo.py)
Merton P0 (σ 0,15; λ_J 0,5; μ_J −0,12; δ_J 0,10), corrección por deriva, r = 3 %, S0 = 100, Δt = 1/120. Vencimiento único de 1 año, las 8 opciones de la malla (puts 70, 75, 85, 95; calls 105, 115, 125, 140). Familia de cobertura D (siete instrumentos, rebalanceo en cada paso). ES al 97,5 %; 20.000 trayectorias, 8.000 para ajustar y 12.000 para medir. 10 semillas nuevas: 91.000 + s.

## Carteras (una unidad por opción; vendida = +, comprada = −)
- L1, todo vendido: las 8 vendidas.
- L2, spreads: vendidas 85 y 95 put, 105 y 115 call; compradas 70 y 75 put, 125 y 140 call.
- L3, puts vendidas y calls compradas: vendidas las 4 puts; compradas las 4 calls.

## Medidas por semilla
1. Capital de cada posición por separado, con su signo, y su suma S.
2. Capital de la cartera, N, con una sola cobertura conjunta.
3. Reducción 1 − N/S.
4. KVA a costo propio 0,08: h·T·S y h·T·N.
5. Operación nueva: capital incremental de vender, y de comprar, una put 95 más en cada cartera, contra su capital por separado.
6. Control: en la muestra de ajuste, N ≤ S debe cumplirse siempre (es un teorema). Fuera de muestra puede fallar por error de estimación; se cuenta.

Mediana y rango intercuartil entre semillas.

## Resultados (corrido el 24-12, después de escribir lo anterior; 10 semillas, medianas, rango intercuartil entre paréntesis)
| Cartera | S | N | Reducción | KVA separado | KVA cartera |
|---|---|---|---|---|---|
| L1 | 39,23 (1,01) | 33,57 (0,79) | 14,1 % (0,5) | 3,14 | 2,69 |
| L2 | 26,41 (0,62) | 17,26 (0,34) | 34,5 % (0,3) | 2,11 | 1,38 |
| L3 | 22,68 (0,66) | 10,85 (0,22) | 52,6 % (0,6) | 1,81 | 0,87 |

Put 95 adicional, capital incremental (por separado: vender 6,19; comprar 3,42): L1 vender 5,63, comprar −5,42; L2 5,89 y −5,69; L3 2,73 y −1,29.
Control: N ≤ S en las 30 carteras, dentro y fuera de muestra; incremental ≤ separado en los 60 casos.
Agregado después del diseño, solo para comprobar la proposición de reparto: las contribuciones suman el capital del libro (error < 1e-12) y ninguna de 240 supera el capital por separado, en la muestra de ajuste.
Código: `../sim/kva_book_demo.py`; salidas `../sim/results_kva_{books,trade,alloc}_*.csv`. Números copiados de esos CSV.

## Divulgación
3 carteras, 2 operaciones nuevas, 1 mundo, 1 vencimiento. Sin datos de mercado.
