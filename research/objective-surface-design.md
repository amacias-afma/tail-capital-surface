# Superficie del funcional J(σ, h) · diseño escrito antes de calcular

Escrito: 24-12-2026. Pedido de Álvaro: una sección que muestre el funcional sobre la malla de σ y h, y si su mínimo cae donde se pusieron los valores sintéticos. Descriptivo, sin regla de decisión. Se muestran también los casos donde el mínimo NO cae en la verdad.

## Funcional
J(σ, h) = Σ_i w_i [C_i − E_i(σ) − h T_i Cap*_i(σ)]², w_i = 1/vega_i². Se reporta √(J/40) en puntos de volatilidad.

## Casos (mercados ya existentes)
| Caso | Mercado | Lectura | Valores puestos (σ, h) | Qué se espera |
|---|---|---|---|---|
| V1 | Black–Scholes sin cargo | browniana | (0,20; 0) | mínimo cerca de la verdad |
| V2 | Merton con cargo | Merton | (0,15; 0,12) | mínimo cerca de la verdad |
| V2E | Esscher con cargo | Merton, corrección por deriva | (0,15; 0,12) | mínimo desplazado |
| V2b | Merton con cargo | browniana | (0,15; 0,12), pero la familia no contiene los saltos | mínimo alto y lejos |

## Cálculo
- Trayectorias: semilla 0 (80.000), 20.000, igual que la calibración. Una sola semilla para el mapa, fijada de antemano; encima, los (σ̂, ĥ) de las 10 semillas desde results_c_*.csv.
- σ de 0,14 a 0,22 en pasos de 0,005 (17 valores), valor justo con ajuste cruzado en cada uno. Capital en 0,14, 0,16, 0,18, 0,20 y 0,22, con spline cúbico.
- h de 0 a 0,5 en pasos de 0,001.
- Curva por opción: h_i(σ) = (C_i − E_i(σ)) / (T_i Cap*_i(σ)), el par que calza exactamente la opción i. Opciones fijadas: las 8 de un año.

## Se reporta
Mínimo en la malla, valores puestos, error en ambos puntos y, por σ, la dispersión de las h_i(σ) entre opciones.

## Extensión por vencimiento (pedida por Álvaro el 24-12, después de ver la primera figura; descriptiva, sin simular de nuevo)
Curvas h_i(σ) y mínimo de J usando solo las 8 opciones de cada vencimiento. σ interpolado a pasos de 0,001. Desde ../sim/results_objective_minima_maturity.csv; semilla 0. (b) = mínimo en el borde de la malla.

| Vencimiento | V2 (σ; h) | V2E (σ; h) | V2b (σ; h), error |
|---|---|---|---|
| 1 mes | 0,148; 0,190 | 0,143; 0,494 | 0,171; 0,500 (b), 2,38 |
| 3 meses | 0,147; 0,161 | 0,140; 0,334 (b) | 0,187; 0,167, 2,25 |
| 6 meses | 0,151; 0,119 | 0,145; 0,230 | 0,194; 0,164, 1,79 |
| 1 año | 0,149; 0,125 | 0,140; 0,219 (b) | 0,201; 0,145, 1,44 |
| 2 años | 0,153; 0,114 | 0,140; 0,196 (b) | 0,211; 0,119, 0,99 |
| Las 40 | 0,151; 0,120 | 0,155; 0,162 | 0,180; 0,494, 2,00 |

Lectura exploratoria, posterior a los datos: con la medida correcta los vencimientos coinciden, con más ruido en los cortos; con otra corrección martingala h baja con el plazo. Una sola semilla y sin ley nula: requiere diseño registrado antes de usarse.

## Resultado (24-12, después de escribir lo anterior; desde ../sim/results_objective_minima.csv)
Mínimo en la malla: V1 (0,200; 0,003), error 0,040; V2 (0,150; 0,124), 0,138; V2E (0,155; 0,162), 0,579; V2b (0,180; 0,494), 1,997. Error en los valores puestos: 0,043; 0,153; 1,190; 4,212.
Dispersión mínima de h_i(σ) entre las 8 opciones de un año: V1 0,024 (en σ = 0,20); V2 0,008 (en 0,15); V2E 0,031 (en 0,14, borde de la malla); V2b 0,795 (en 0,21).
En V2E las opciones de un año por sí solas no ubican el mínimo de la malla completa: hacen falta los demás vencimientos.
Código: `../sim/objective_surface.py`, `analyse_objective.py`, `plot_objective.py`; figuras en `../paper/figures/`.
