# Progreso: Análisis estructural avanzado (matricial)

## Estado
- [x] Hito 0. Entorno, estructura y PDF de prueba
- [x] Hito 1. Plan del libro presentado (`hitos/01-plan.qmd`): **pendiente de aprobación**
- [ ] Hito 2. Capítulo 1 piloto
- [ ] Hitos 3 a 15. Capítulos 2 a 14, uno por hito
- [ ] Penúltimo hito. Apéndices, soluciones, formulario e índice alfabético
- [ ] Hito final. Revisión integral y PDF definitivo

## Cómo retomar
1. `coleccion/instalar.sh` (Ubuntu 24.04, como root).
2. `coleccion/construir.sh 01-matricial`: pruebas, PDF, control de desbordes y ZIP en `coleccion/entregas/`.
3. Al empezar el Hito 2, retirar `hitos/` de `_quarto.yml` y escribir el prefacio en `index.qmd`.

## Decisiones técnicas
- Quarto 1.11.10 desde conda-forge: la descarga desde GitHub está bloqueada en el entorno. TeX Live 2023 de Ubuntu en lugar de TinyTeX.
- Bibliografía con biblatex y biber, estilo APA. Fuente Libertinus en texto, fórmulas y gráficos.
- Numerados por Quarto: `#def-`, `#thm-`, `#exm-`, `#fig-`, `#tbl-`, `#eq-`; demostración con `.proof`.
- Cajas propias: `.error-frecuente`, `.idea-clave`, `.nota-diseno` (atributo `titulo`).
- Índice alfabético: `[término]{.indice}` o `{.indice entrada="nivel1!nivel2"}`.
- Paleta: azul #2A5FA5 / #1F3A5F, terracota #C0562B y gris #5F6B73. En los gráficos, el trazo también distingue las series.

## Notación
Fuente única: `comun/_notacion.qmd`. Macros en `comun/preambulo.tex` (`\mat`, `\vet`, `\loc`, `\T`, `\dv`, `\dvn`).

## Por aprobar
Índice, convenio de signos, punto decimal, numeración por capítulo y autoría de la portada.

## [VERIFICAR]
- NTE E.030: texto consolidado tras RM 183-2026-VIVIENDA y RM 217-2026-VIVIENDA.
- NTE E.020: si existe alguna modificación posterior a 2006.
