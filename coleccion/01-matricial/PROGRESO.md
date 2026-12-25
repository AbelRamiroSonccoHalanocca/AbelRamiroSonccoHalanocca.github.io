# Progreso: Análisis estructural avanzado (matricial)

## Estado
- [x] Hito 0. Entorno, estructura y PDF de prueba
- [x] Hito 1. Plan del libro aprobado (`hitos/01-plan.qmd`; ya no se incluye en el PDF)
- [x] Hito 2. Prefacio, símbolos y capítulo 1 piloto: aprobado
- [x] Hito 3. Capítulo 2, trabajo y energía: aprobado
- [x] Hito 4. Capítulo 3, flexibilidad y rigidez: **entregado**
- [x] Hito 5. Capítulo 4, armaduras planas y espaciales: aprobado
- [x] Hito 6. Capítulo 5, vigas: aprobado
- [x] Hito 7. Capítulo 6, pórticos planos: aprobado
- [x] Hito 8. Capítulo 7, parrillas y pórticos espaciales: aprobado
- [x] Hito 9. Capítulo 8, elementos y conexiones especiales: **entregado**
- [ ] Hito 10. Capítulo 9, acciones indirectas y ligaduras: **a medias** (ver `coleccion/CONTINUAR.md`)
- [ ] Hitos 11 a 15. Capítulos 10 a 14, uno por hito
- [x] Hito 4b. Capítulos 1 y 2 ampliados al nivel de detalle del 3, a petición del usuario: **entregado**
- [ ] Penúltimo hito. Apéndices, soluciones, formulario e índice alfabético
- [ ] Hito final. Revisión integral y PDF definitivo

## Cómo retomar
1. `coleccion/instalar.sh` (Ubuntu 24.04, como root).
2. `coleccion/construir.sh 01-matricial`: pruebas, PDF, control de desbordes y ZIP en `coleccion/entregas/`.
3. Leer el capítulo piloto antes de escribir el siguiente: `capitulos/01-sistema-discreto.qmd` (teoría), `_01-ejemplos.qmd` y `_01-cierre.qmd` (código a lecturas).

## Contenido del capítulo 1
- Un GDL por nudo. 3 lemas (el tercero, Cholesky), 6 teoremas y 1 corolario, todos demostrados.
- Caso conductor (`#sec-conductor`): soporte de dos niveles, k = 40, 20 y 10 kN/mm, f2 = 20, f3 = 40 kN; u = 1 y 2 mm, s = 40, 20 y 20 kN.
- 9 ejemplos (3 básicos, 3 intermedios, 2 avanzados, 1 integrador), 14 ejercicios y 10 preguntas.
- Código: `matricial.py` (núcleo que crecerá con el libro), `edificio.py` y `pilote.py`.
- Pruebas: `test_01_teoria.py`, `test_01_ejemplos.py` y `test_01_ejercicios.py`.
- Compromisos con capítulos posteriores: origen de B transpuesta (cap. 2), error de suponer vigas rígidas (cap. 6) y control económico de singularidad (cap. 11).

## Contenido del capítulo 2
- Etiquetas con prefijo `2-` (`#thm-2-ritz`, `#exm-2-viga`...). Usar `N-` en cada capítulo N.
- 2 lemas, 7 teoremas y 2 corolarios (el segundo, carga unitaria con temperatura y asentamientos). 9 ejemplos (3, 3, 2 y 1), 14 ejercicios, 10 preguntas.
- Código: `energia.py` (integrar, carga_unitaria, ritz). Pruebas: `test_02_*.py`.
- En los ejemplos con descensos, v es positivo hacia abajo y se avisa; la teoría usa el convenio general.
- Compromisos: elemento viga desde Ritz (cap. 5), líneas de influencia por Betti (cap. 12).

- Casos conductores: el soporte del cap. 1 y un voladizo de L = 3 m, EI = 18 000 kN·m², P = 20 kN (punta 10 mm).
- Errata corregida en la ampliación: a la respuesta del ejercicio de Ritz con una función le faltaba el factor L.

## Contenido del capítulo 3
- 3 lemas, 7 teoremas y 2 corolarios. 9 ejemplos (3, 3, 2 y 1), 15 ejercicios, 10 preguntas.
- Se omite el subíndice l: B, K, u y f se refieren a los grados de libertad libres. d0 es la deformación impuesta (barra corta: negativa).
- Caso conductor: panel cuadrado de seis barras, resuelto paso a paso junto a cada teorema.
- Código: `dual.py` (armadura_plana, rigidez, base_estatica, flexibilidad, redundancia, viga_continua). Pruebas: `test_03_*.py`.
- Compromisos: rigidez de armaduras sin formar B (cap. 4), momentos de empotramiento (cap. 5), elementos rígidos y mal condicionados (cap. 11), rigidez geométrica de barras tensadas (cap. 13).

## Contenido del capítulo 4
- 2 lemas, 6 teoremas y 1 corolario. 9 ejemplos (3, 3, 2 y 1), 14 ejercicios, 10 preguntas.
- Caso conductor: armadura triangular de 8 x 3 m, H = 16 y V = 48 kN; u2 = 2, u3 = 1.3125, v3 = -3 mm; s = 40, -30 y -50 kN.
- Integrador: quiosco de 12 barras y 12 GDL que es un mecanismo (anillo de n lados: estable solo si n es impar); se corrige con la barra 13.
- Código: `armadura.py` (rigidez_barra, destinos, ensamblar, mecanismos, resolver), en 2D y 3D. Pruebas: `test_04_*.py`.
- Compromisos: orientación de la sección en 3D (cap. 7), uniones rígidas (cap. 6), dispersión de K y control económico de singularidad (cap. 11), pandeo y no linealidad geométrica (cap. 13).

## Contenido del capítulo 5
- 1 lema, 6 teoremas y 2 corolarios. 9 ejemplos (3, 3, 2 y 1), 14 ejercicios, 10 preguntas.
- Idea conductora: bloquear y soltar; la matriz no basta, importa cómo entra la carga y cómo se recupera el momento.
- Caso conductor: A empotrado, B y C simples, luces 6 y 3 m, EI = 18 000 kN·m², w = 20 kN/m en AB y P = 80 kN en el centro de BC; giros 0.5 y 1.0 mrad; M_A = -63, M_B = -54 kN·m.
- Convenio de cargas: q y P positivas hacia arriba en la teoría y en el código; las tablas usan w y P hacia abajo.
- Integrador: viga de 6, 8 y 6 m con EI = 60 000 kN·m² (la del cap. 3) y sobrecarga alternada; envolvente.
- Código: `viga.py` (rigidez_viga, hermite, equivalentes, clase Viga con extremos y esfuerzos). Pruebas: `test_05_*.py`.
- Compromisos: elemento de seis GDL (cap. 6); corte, rótulas por condensación, sección variable y Winkler (cap. 8); cargas parciales y móviles (cap. 12); rigidez geométrica (cap. 13).

## Contenido del capítulo 6
- 1 lema, 7 teoremas y 2 corolarios. 9 ejemplos (3, 3, 2 y 1), 14 ejercicios, 10 preguntas.
- Idea conductora: el nudo reparte; una barra de pórtico es una barra más una viga, y el momento da la vuelta a la esquina.
- Caso conductor: pórtico de 6 x 4 m, bases empotradas, EI = 24 000 kN·m² en todas las barras, EA = 1.2e6 kN, w = 32 kN/m y H = 45 kN. Inextensible: u = 8 mm, giros -1.5 (H) y ∓3.0 mrad (w); momentos 54, 36, 72 y 72 kN·m.
- Integrador: tres pisos, vanos de 6 y 4 m, w = 30 kN/m y fuerzas de 40, 60 y 80 kN; deriva superior 14.77 mm. Reutilizable en los caps. 10, 13 y 14.
- Código: `portico.py` (rigidez_local, transformacion, clase Portico con extremos, esfuerzos, rótulas e inextensible), `edificios.py` (marco regular) y `dibujo.py` (diagramas). Pruebas: `test_06_*.py`.
- Barras numeradas desde 1 en `Portico.extremos(e)`; en `Viga.extremos(e)` se numeran desde 0.
- Compromisos: brazos rígidos y uniones semirrígidas (cap. 8); condensación y rigidez lateral de pórticos (cap. 10); P-Δ y pandeo (cap. 13); combinaciones, fisuración y límites de deriva (cap. 14).

## Contenido del capítulo 7
- 2 lemas, 9 teoremas y 1 corolario. 9 ejemplos (3, 3, 2 y 1), 14 ejercicios, 10 preguntas.
- Idea conductora: en una esquina, la flexión de una barra es la torsión de la otra; importa dónde está la rigidez, no solo cuánta hay.
- Caso conductor: balcón en esquina, L = 3 m, EI = 18 000 y GJ = 9000 kN·m², P = 40 kN; u = -7.5 mm, giros 3.33 mrad, M = 50 y 10, torsor 10 kN·m.
- Integrador: edificio de dos pisos, planta de 5 x 8 m, columnas de 0.30 x 0.50 m; al girar dos columnas la deriva máxima baja de 12.83 a 10.00 mm. Reutilizable en los caps. 10 y 14.
- Desplazamientos u_x, u_y, u_z y giros θ_x, θ_y, θ_z; z vertical. θ_y = -u_z'. M_y > 0 tracciona la cara +z local: el momento con tracción abajo es -M_y.
- Orientación: `ejes(xi, xj, ref, gamma)`; referencia vertical y, en columnas, el eje global x. Con γ = 0, I_y resiste las fuerzas en x.
- Código: `espacial.py` (Espacial, parrilla, diafragmas), `secciones.py` (J, canal) y `edificio3d.py`. Pruebas: `test_07_*.py`.
- Se acepta sin demostrar, y se avisa en el texto, que el problema de Neumann del alabeo tiene solución.
- Compromisos: brazos rígidos (cap. 8), ligaduras en general (cap. 9), reducción a tres movimientos por piso (cap. 10), reducción de GJ, excentricidad accidental y derivas según norma (cap. 14).

## Contenido del capítulo 8
- 2 lemas (Schur, Gauss), 7 teoremas y 2 corolarios. 9 ejemplos (3, 3, 2 y 1), 14 ejercicios, 10 preguntas.
- Idea conductora: las flexibilidades de una misma barra se suman (flexión, corte, uniones) y después se invierte; el brazo rígido es un cambio de coordenadas; Winkler exige resolver la ecuación.
- Caso conductor: dintel de 0.25 x 0.60 m, luz 1.20 m entre muros de 3.60 m (4.80 m entre ejes), E = 25 y G = 10 GPa, EI = 112 500 kN·m², Φ = 0.75. Con los muros girados 1e-4 rad, V = 214 kN (5.9 si se modela de eje a eje).
- Integrador: muro acoplado de 8 pisos de 3 m, w = 40 kN/m; techo 8.05 mm, T = 1486 kN, acoplamiento 62 %. Contrastado con el medio continuo (thm-8-acoplado). Reutilizable en los caps. 10 y 14.
- Signo del corte: v' = θ - V/(GA_s); el grado de libertad es el giro de la sección.
- Código: `elementos.py` (condensar, flexibilidad, timoshenko, winkler, brazos, Barra, Marco) y `muro_acoplado.py`. Pruebas: `test_08_*.py`.
- `Marco.nudos(e)` da fuerzas en los nudos y `Marco.caras(e)`, en los extremos del tramo flexible; barras desde 1.
- Compromisos: ligaduras en general (cap. 9), condensación de estructuras completas (cap. 10), axial en barras flexibles (cap. 13), rigideces efectivas y dinteles según norma (cap. 14).

## Extensión y detalle (petición del usuario en el Hito 4)
Los capítulos 1 y 2 le parecieron cortos o resumidos. Desde el 3: explicación en palabras antes y después de cada resultado, un caso numérico corto junto a cada teorema, cuentas intermedias visibles y soluciones de impares sin saltos. No rellenar.

## Pautas de redacción
- `%` va fuera de las fórmulas; `\,\%` en modo matemático detiene LaTeX. Con prima y transpuesta: `{\mat{G}'}\T`.
- `\Needspace{n\baselineskip}` antes de un título o tabla evita que quede partido.
- Si `construir.sh` avisa de una página que rebasa el margen inferior, fijar la figura con `fig-pos="H"`.
- En tablas y texto corrido, fracciones con barra (abL/3): las apiladas chocan entre líneas.
- La caja de ejemplo contiene solo el enunciado; la figura y la solución van fuera y se cierran con `\finej`.
- En demostraciones se escribe `*Parte (a).*`; un `(a)` al inicio de párrafo crea una lista.
- No usar `\underbrace` ni cuatro primas: la fuente matemática no los compone bien.

- No existe `\sen`: usar `\operatorname{sen}`. Un ejercicio tampoco debe empezar por `(a)`. Tampoco existe `\pdv`. Los números de una tabla se copian de las pruebas, no de memoria.
- No poner código en cursiva (`*...`x`...*`): la fuente monoespaciada no tiene itálica.

## Decisiones técnicas
- Quarto 1.11.10 desde conda-forge: la descarga desde GitHub está bloqueada en el entorno. TeX Live 2023 de Ubuntu en lugar de TinyTeX.
- Bibliografía con biblatex y biber, estilo APA. Fuente Libertinus en texto, fórmulas y gráficos.
- Numerados por Quarto: `#def-`, `#thm-`, `#exm-`, `#fig-`, `#tbl-`, `#eq-`; demostración con `.proof`.
- Cajas propias: `.error-frecuente`, `.idea-clave`, `.nota-diseno` (atributo `titulo`).
- Índice alfabético: `[término]{.indice}` o `{.indice entrada="nivel1!nivel2"}`.
- Paleta: azul #2A5FA5 / #1F3A5F, terracota #C0562B y gris #5F6B73. En los gráficos, el trazo también distingue las series.

## Notación
Fuente única: `comun/_notacion.qmd`. Macros en `comun/preambulo.tex` (`\mat`, `\vet`, `\loc`, `\T`, `\dv`, `\dvn`).

Añadidos en el Hito 2: S, s, r, n_e, n_l, g_h y g_m. En el Hito 3: δu, δv, κ, φ_i, a_i, M_1, N_1, V_1 y R. En el Hito 5: n (vector unitario), g, n_n, λ_i y q_i. En el Hito 6: ξ, ψ, v_h y v_p. En el Hito 7: a, b, g, i, ρ, η, n_r, L_h, w_h, p y Z_u (g = 6EI/L² solo en los caps. 6 y 7). En el Hito 8: ω, I_ω, φ, C_J, A_m, q_f, c_t, β, γ, γ_p, e, m_t, U, V y Θ. En el Hito 9: K*, f*, t_i, p_i, F de barra, e, e0, k_θ, ζ, c1, c2, ℓ, H, k_0, k_w, λ (Winkler, solo cap. 8), K_1 a K_4, T, α y k_b. En el Hito 4b: U en negrita (factor de Cholesky; R queda para la rotación), P_v y θ (P-Δ), ε0 y κ0 (deformaciones impuestas). En el Hito 4: C, d0, G0, G, x, F_x, Z y r_e.

## Por decidir
Autoría de la portada (sin nombre por ahora).

## [VERIFICAR]
- NTE E.030: texto consolidado tras RM 183-2026-VIVIENDA y RM 217-2026-VIVIENDA.
- NTE E.020: si existe alguna modificación posterior a 2006.
