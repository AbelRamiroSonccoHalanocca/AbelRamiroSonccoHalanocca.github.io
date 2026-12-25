# Cómo continuar esta colección en otra sesión o cuenta

## Primer mensaje sugerido
> Lee `coleccion/ENCARGO.md`, `coleccion/CONTINUAR.md` y `coleccion/01-matricial/PROGRESO.md`, y después el capítulo piloto. No rehagas lo aprobado. Los hitos 0 a 9 ya están hechos. Termina el capítulo 9 (Hito 10) y detente.

## El encargo, en resumen
El texto original completo, con la lista de los 33 cursos, está en `ENCARGO.md`. Los hitos 0 a 9 ya están hechos: su apartado «EMPIEZA» ya se cumplió. Después el usuario pidió más detalle, porque los primeros capítulos le parecieron cortos.

- Colección de libros de maestría en ingeniería estructural, en español, **un curso a la vez y por hitos**. Curso actual: Análisis Estructural Avanzado (Matricial), 14 capítulos. No pasar a otro curso sin orden expresa.
- Lector: ingeniero civil que estudia solo. Repasar cada herramienta antes de usarla y explicar el porqué. No resumir en exceso ni rellenar.
- Herramientas: Quarto book, un `.qmd` por capítulo, LuaLaTeX, Python y TikZ. Si algo no se puede instalar, avisar; no cambiar de herramienta en silencio.
- Diseño: A4, 11 pt, figuras vectoriales con ejes y unidades, legible en blanco y negro, nada fuera del margen.
- Cada capítulo: problema real; objetivos; repaso matemático; idea física con figura antes de las ecuaciones; teoría; demostraciones completas; límites; procedimiento; ejemplos (nivel 1: 2 o 3, nivel 2: 2 o 3, nivel 3: 1 o 2, nivel 4: 1 integrador); Python comparado con el cálculo a mano; errores frecuentes; formulario de una página; 10 a 15 ejercicios (respuestas de todos y solución completa de los impares); preguntas orales; lecturas.
- Cada ejemplo: enunciado, figura, datos con unidades, qué se pide, estrategia, solución sin saltos, verificación por otro camino, interpretación.
- Rigor: unidades SI; cada número comprobado con Python y guardado en `pruebas/`; **no inventar referencias, datos ni valores**; lo no confirmado se marca [VERIFICAR]; normas con edición y artículo; redacción propia.
- Al cerrar un hito: compilar y revisar las páginas a la vista, ejecutar todas las pruebas, actualizar `PROGRESO.md`, entregar PDF y ZIP, resumir en 8 líneas como máximo y esperar a que el usuario escriba «continúa».

## Dónde está todo
Rama `claude/nice-goldberg-m2uc0h`. Instalar con `coleccion/instalar.sh` y construir con `coleccion/construir.sh 01-matricial`.

## Estado del capítulo 9 (Hito 10): a medias
Hecho:
- `capitulos/09-acciones.qmd`: teoría completa, **sin compilar ni revisar a la vista**. No está todavía en `_quarto.yml`, así que el libro compila con los capítulos 1 a 8.
- `codigo/ligaduras.py` y `codigo/puente.py`, ejecutados pero **sin pruebas de pytest**.
- `hitos/notas-09/`: guiones que imprimen los números (ejecutar desde `01-matricial`). Borrar la carpeta al cerrar el hito.

Falta:
1. `capitulos/_09-ejemplos.qmd`, con 9 ejemplos: `exm-9-perfil`, `exm-9-inclinado`, `exm-9-gato` | `exm-9-asientos`, `exm-9-enderezar`, `exm-9-reparto` | `exm-9-nave`, `exm-9-losa` | `exm-9-puente`.
2. `capitulos/_09-cierre.qmd` (Python, errores, formulario, 14 ejercicios, 10 preguntas, lecturas). La teoría ya cita `exr-9-apoyos` y `exr-9-inercia`.
3. Soluciones en `apendices/soluciones.qmd`, símbolos en `../comun/_notacion.qmd` (D, c, μ, η, F_c, k_c, σ_r, S_a, x_0), pruebas `test_09_*.py`, línea en `_quarto.yml` y `PROGRESO.md`.
4. En la teoría, poner el `%` fuera de la fórmula en «`= 23 %`» (caso conductor de la penalización).

## Números ya calculados
- **Pasarela** (caso conductor): 720, 216 y 166 kN; con viento de 90 kN, u = −6.2 y 4.6 mm, 276 kN (212 con la pasarela real).
- **Perfil** (0.40 x 1.00 m, 20 °C a cero en 0.40 m, α = 1e-5, E = 30 GPa): ε0 = 4.0e-5, κ0 = −1.76e-4 1/m; σ_r = −1.44 abajo, +1.728 a 0.60 m, −2.16 MPa arriba; biempotrada: N = −480 kN, M = +176 kN·m, y arriba −1.2 − 2.64 − 2.16 = −6.0 MPa.
- **Rodillo a 30°** (L = 6 m, EI = 24 000, EA = 1.2e6, w = 32): avance −0.2399 mm, θ = 5.970 mrad, reacción 83.09 kN (−41.5; 71.96); en A, 120.0 kN y 144.2 kN·m.
- **Gateo** (2 tramos de 12 m, w = 30, EI = 1.2e6): M_B = −540 + 25 por mm; para igualar momentos, 370.6 kN·m con 6.78 mm (m² − 3m + 1/4 = 0).
- **Asientos** (tramos 8, 10 y 8 m, EI = 150 000; 10, 18, 22 y 12 mm): r = 0.48, 3.15, −8.66 y 5.02 kN; M_B = 3.8, M_C = 40.2; solo B, 10 mm: 68.5 y −44.0; con apoyos de 20 000 kN/m: r = 0.79, 2.21, −7.55 y 4.55.
- **Enderezar** (pórtico del cap. 6, k = 5.625 y diagonal 9.60 kN/mm): 10 mm exigen acortar 13.2 mm; diagonal 67.6 kN; momentos 67.5 y 45.0; con EA real, 9.86 y 10.0 mm.
- **Reparto** (pórticos de 40, 10 y 40 kN/mm; cargas 22.5, 45 y 22.5 kN): u1 = (22.5 + 9k_d)/(40 + 9k_d), u2 = 9 − 8u1; pórtico central 45, 26.5, 16.4, 11.5 y 10.1 kN para k_d = 0, 5, 20, 100 y 1667.
- **Nave** (10 vanos de 6 m, h = 4 m, EI = 24 000, EA = 1.2e6, −30 °C equivalentes, α = 1e-5): extremo 7.72 mm y 50.2 kN·m; dos bloques de 30 m, 4.29 mm y 27.6; con diafragma rígido, 0 y 360 kN en las vigas; bases articuladas, 8.66 mm y 19.9.
- **Losa** (edificio del cap. 7, 18 ligaduras sobre 48 movimientos): la losa entrega a los pórticos AB y CD 39.7 y 20.3 kN en el piso 1, y 51.0 y 49.0 en el 2; error relativo de la penalización 1.6e-2 (η = 1e4), 7.5e-6 (1e8), mínimo 7e-9 (1e11), 4.4e-4 (1e16), 0.74 (1e20).
- **Puente** (30, 40 y 30 m, w = 140 kN/m, EI = 70.66e6, sección en `puente.py`): momentos en P1, centro y P2: peso −17 694, 10 306, −17 694; gradiente de 15 °C 5007 en los tres; P1 baja 15 mm 3238, 589, −2061; suma −9449, 15 902, −14 748. σ_r = −1.56 arriba, +2.21 a 1.60 m y −0.70 MPa abajo. Con +25 °C y k = 3000, 51 840, 18 892 y 3000: punto fijo en 41.4 m; fuerzas −31, −148, 135 y 44 kN.

## Lista de ejercicios prevista
1 clasificar casos; 2 holgura de 5 mm (116 kN rígida, 89.2 real); 3 perfil parabólico, ε0 = αT0/3, κ0 = −αT0/h; 4 tres resortes con balancín (−0.6, 0.6, 1.8 mm; μ = 6 kN); 5 `apoyos`, K* de tres apoyos; 6 apoyo elástico (15.5 kN); 7 `inercia`, m valores propios negativos; 8 cambio de nudo maestro; 9 penalización corregida, el error se multiplica por k/(η + k); 10 reciprocidad; 11 apoyo elastomérico para limitar a 30 kN (3390 kN/m); 12 nave con bases articuladas; 13 bajar las dos pilas para igualar momentos (47 mm; empeora con el gradiente); 14 puente con −7 °C y P2 25 mm abajo (−23 466, 8950, −14 634).
