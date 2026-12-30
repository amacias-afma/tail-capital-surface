# Diseños y pre-registros

Documentos de diseño escritos antes de cada corrida (copias de los documentos del proyecto de Claude "43 AFMA · Quant Lab"; la fecha de cada uno está en su encabezado). El resultado de cada diseño está al final del documento o en `../paper/`.

| Archivo | Experimento | Estado |
|---|---|---|
| g2-p-uncertainty-design.md | G2: ¿sobrevive ĥ a la incertidumbre de P? | Corrido: no informativo |
| stage0-detection.md | Etapa 0: detección con tres salidas, y su validación E1–E4 | Reemplazado por stage0-redesign.md, no corrido |
| v4-premium-design.md | V4: separar capital de una prima explícita | Archivado sin correr (G2 no pasó) |
| c1-es-vs-variance-design.md | C1: cargo ES contra cargo varianza | Corrido: distinguibles |
| c1b-es-vs-sd-design.md | C1b: cargo ES contra desviación estándar | Corrido: separación débil con escala T |
| remediation-run-c.md | Re-corrida C tras los referees | Corrido: V1 y V2 cumplen |
| kva-book-design.md | Uso (f): KVA a nivel de cartera | Corrido: descriptivo |
| objective-surface-design.md | Superficie del funcional J(σ, h) | Corrido: descriptivo |
| term-structure-test-design.md | Un σ contra un σ por vencimiento | Corrido: el σ único no recupera h; σ por vencimiento sí |
| amendment-sigma-by-maturity.md | Tabla 1 con un σ por vencimiento | Corrido: V1 y V2 cumplen; V2E y V2b limitan la lectura |
| common-h-test-design.md | Un h común a varios subyacentes, con saltos fijos y ajustados | Corrido: cumple con saltos fijos; con saltos ajustados falla fuera de la familia |
| stage0-redesign.md | Etapa 0: ¿se puede medir un cargo? | Corrido: cumple las tres reglas principales; falla el aviso |

Cálculos exploratorios, sin diseño previo: `../sim/exploratory/` (formas de σ(T)) y `../sim/check_new_results.py` (búsqueda de contraejemplos a los resultados nuevos).

El diseño de la demostración de usos está en el encabezado de `../sim/uses_demo.py`.
