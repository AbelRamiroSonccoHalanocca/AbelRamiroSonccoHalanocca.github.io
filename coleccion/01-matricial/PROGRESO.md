# Progreso: Análisis estructural avanzado (matricial)

## Estado
- [x] Hito 0. Entorno, estructura y PDF de prueba
- [x] Hito 1. Plan del libro aprobado (`hitos/01-plan.qmd`; ya no se incluye en el PDF)
- [x] Hito 2. Prefacio, símbolos y capítulo 1 piloto: **pendiente de comentarios**
- [ ] Hitos 3 a 15. Capítulos 2 a 14, uno por hito
- [ ] Penúltimo hito. Apéndices, soluciones, formulario e índice alfabético
- [ ] Hito final. Revisión integral y PDF definitivo

## Cómo retomar
1. `coleccion/instalar.sh` (Ubuntu 24.04, como root).
2. `coleccion/construir.sh 01-matricial`: pruebas, PDF, control de desbordes y ZIP en `coleccion/entregas/`.
3. Leer el capítulo piloto antes de escribir el siguiente: `capitulos/01-sistema-discreto.qmd` (teoría), `_01-ejemplos.qmd` y `_01-cierre.qmd` (código a lecturas).

## Contenido del capítulo 1
- Un GDL por nudo. 2 lemas, 6 teoremas y 1 corolario, todos demostrados.
- 9 ejemplos (3 básicos, 3 intermedios, 2 avanzados, 1 integrador), 14 ejercicios y 10 preguntas.
- Código: `matricial.py` (núcleo que crecerá con el libro), `edificio.py` y `pilote.py`.
- Pruebas: `test_01_teoria.py`, `test_01_ejemplos.py` y `test_01_ejercicios.py`.
- Compromisos con capítulos posteriores: origen de B transpuesta (cap. 2), error de suponer vigas rígidas (cap. 6) y control económico de singularidad (cap. 11).

## Pautas de redacción
- La caja de ejemplo contiene solo el enunciado; la figura y la solución van fuera y se cierran con `\finej`.
- En demostraciones se escribe `*Parte (a).*`; un `(a)` al inicio de párrafo crea una lista.
- No usar `\underbrace` ni cuatro primas: la fuente matemática no los compone bien.

## Decisiones técnicas
- Quarto 1.11.10 desde conda-forge: la descarga desde GitHub está bloqueada en el entorno. TeX Live 2023 de Ubuntu en lugar de TinyTeX.
- Bibliografía con biblatex y biber, estilo APA. Fuente Libertinus en texto, fórmulas y gráficos.
- Numerados por Quarto: `#def-`, `#thm-`, `#exm-`, `#fig-`, `#tbl-`, `#eq-`; demostración con `.proof`.
- Cajas propias: `.error-frecuente`, `.idea-clave`, `.nota-diseno` (atributo `titulo`).
- Índice alfabético: `[término]{.indice}` o `{.indice entrada="nivel1!nivel2"}`.
- Paleta: azul #2A5FA5 / #1F3A5F, terracota #C0562B y gris #5F6B73. En los gráficos, el trazo también distingue las series.

## Notación
Fuente única: `comun/_notacion.qmd`. Macros en `comun/preambulo.tex` (`\mat`, `\vet`, `\loc`, `\T`, `\dv`, `\dvn`).

Añadidos en el Hito 2: S, s, r, n_e, n_l, g_h y g_m.

## Por decidir
Autoría de la portada (sin nombre por ahora) y comentarios sobre estilo, profundidad y diseño del piloto.

## [VERIFICAR]
- NTE E.030: texto consolidado tras RM 183-2026-VIVIENDA y RM 217-2026-VIVIENDA.
- NTE E.020: si existe alguna modificación posterior a 2006.
