# Diseños y pre-registros

Documentos de diseño escritos antes de cada corrida (copias de los documentos del proyecto de Claude "43 AFMA · Quant Lab"; la fecha de cada uno está en su encabezado). El resultado de cada diseño está al final del documento o en `../paper/`.

| Archivo | Experimento | Estado |
|---|---|---|
| g2-p-uncertainty-design.md | G2: ¿sobrevive ĥ a la incertidumbre de P? | Corrido: no informativo |
| stage0-detection.md | Etapa 0: detección con tres salidas, y su validación E1–E4 | Diseñado, no corrido |
| v4-premium-design.md | V4: separar capital de una prima explícita | Archivado sin correr (G2 no pasó) |
| c1-es-vs-variance-design.md | C1: cargo ES contra cargo varianza | Corrido: distinguibles |
| c1b-es-vs-sd-design.md | C1b: cargo ES contra desviación estándar | Corrido: separación débil con escala T |
| remediation-run-c.md | Re-corrida C tras los referees | Corrido: V1 y V2 cumplen |
| kva-book-design.md | Uso (f): KVA a nivel de cartera | Corrido: descriptivo |
| objective-surface-design.md | Superficie del funcional J(σ, h) | Corrido: descriptivo |
| term-structure-test-design.md | Un σ contra un σ por vencimiento | Corrido: el σ único no recupera h; σ por vencimiento sí |

El diseño de la demostración de usos está en el encabezado de `../sim/uses_demo.py`.
