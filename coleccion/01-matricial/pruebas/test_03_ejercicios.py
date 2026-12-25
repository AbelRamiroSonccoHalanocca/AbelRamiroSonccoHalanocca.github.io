"""Capítulo 3: respuestas de los ejercicios."""
import re
from pathlib import Path
import numpy as np
import pytest
import dual
from dual import base_estatica, flexibilidad, redundancia, rigidez, viga_continua
from test_03_ejemplos import B3, C3, integrador
from test_03_teoria import panel

ap = pytest.approx


def test_holgura():
    B, C = np.array([[1.], [-1]]), np.diag([1/100, 1/150])
    u, s = rigidez(B, C, np.array([50.]), np.array([0, -.1]))
    assert u[0] == ap(.26) and s == ap([26, -24])
    assert rigidez(B, C, np.array([50.]))[1] == ap([20, -30])


def test_equivalentes():
    assert np.array([[1, -2], [1, 2]]).T @ [30, 50] == ap([80, 40])


def test_otra_primaria_y_lado_caliente():
    B, C, L = panel(); f = np.array([0, 60., 0, 0, 0])
    G0, G = base_estatica(B, [4])
    assert G0 @ f == ap([60, 0, 60, 60, 0, -84.85], abs=.005)
    assert (G.T @ C @ G0 @ f)[0] == ap(-3.7092, abs=5e-5)
    assert flexibilidad(B, C, f, [4])[1] == ap([23.79, -36.21, 23.79, 23.79, 51.21, -33.64], abs=.005)
    d = np.zeros(6); d[0] = 12e-6*20*3000
    assert rigidez(B, C, 0*f, d)[1] == ap([-4.97]*4 + [7.03]*2, abs=.005)


def test_dos_tramos():
    for EI, M in ((4e4, -24.1), (8e4, 14.3)):
        B, C, d = viga_continua([5, 5], EI, [20, 20], [0, -.008, 0])
        assert rigidez(B, C, np.zeros(3), d)[1][1] == ap(M)


def test_pilotes_verticales():
    x = np.array([-1.8, -.6, .6, 1.8]); B = np.c_[0*x, x**0, -x]
    assert np.linalg.matrix_rank(B) == 2
    for g in ([1, -1, -1, 1], [1, -3, 3, -1]):
        assert B.T @ g == ap(np.zeros(3), abs=1e-12)


def test_proyector():
    B, C, f, *_ = integrador()
    G0, G = base_estatica(B, [7, 9])
    R = G @ np.linalg.solve(G.T @ C @ G, G.T @ C)
    assert R @ R == ap(R) and R @ G == ap(G) and np.trace(R) == ap(2)
    s0 = G0 @ f
    assert s0 - R @ s0 == ap(rigidez(B, C, f)[1])


def test_panel_abierto():
    B = panel()[0][:4]
    assert B.T @ [0, 0, 7, 0] == ap([0, 7, 0, -7, 0])


def test_falla_de_diagonal():
    B, C, f, _, A = integrador(); k = [e for e in range(10) if e != 7]
    u, s = rigidez(B[k], C[np.ix_(k, k)], f)
    assert s == ap([-80, -40, 240, 40, 30, -30, -200, -50, 50])
    assert -u[7] == ap(18.9, abs=.05) and 200/103.4 == ap(1.93, abs=.005)


def test_duplicar_rigidez():
    D = np.diag([.05, .0125, .05])
    assert rigidez(B3, D, np.array([0, -100.]))[1][1] == ap(75.8, abs=.05)
    assert redundancia(B3, D)[1, 1] == ap(.242, abs=5e-4) and 60.9756*1.3902 == ap(84.8, abs=.05)


def test_betti_de_montaje():
    B, C, f, *_ = integrador(); s = []
    for a, b in ((6, 4), (4, 6)):
        d = np.zeros(10); d[a] = -3; s.append(rigidez(B, C, 0*f, d)[1][b])
    assert s == ap([-24.60, -24.60], abs=.005)


def test_tensor():
    B, C, f, d0, _ = integrador()
    s = rigidez(B, C, f, d0/3*.2304)[1]
    assert s[7] == ap(100, abs=.01) and s[6] == ap(-100, abs=.01)


def test_cotas():
    inf, sup = 100*1.5 - 65.6*1.5**2/2, (2*.05*25**2 + .025*60**2)/2
    assert (inf, sup) == ap((76.2, 76.25))
    v = -rigidez(B3, C3, np.array([0, -100.]))[0][1]
    assert inf/50 <= v <= sup/50 and v == ap(1.5244, abs=5e-5)


def test_resortes_rigidos():
    a = 1e6
    assert np.linalg.cond([[1 + a, -a], [-a, a]]) == ap(4*a, rel=1e-3)
    assert np.linalg.cond([[a + 1, -1], [-1, 1]]) == ap(a, rel=1e-3)


def test_paneles_con_el_codigo_impreso():
    """Ejecuta el programa tal como aparece en el apéndice y compara su tabla."""
    texto = (Path(__file__).parents[1]/"apendices/soluciones.qmd").read_text()
    codigo = re.search(r"def paneles.*?(?=\n```)", texto, re.S).group()
    e = {**vars(dual)}; exec(codigo, e)
    filas = re.findall(r"^\| (\d) \| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \|$", texto, re.M)
    assert len(filas) == 4
    for n, *v in filas:
        assert e["paneles"](int(n)) == ap([float(q) for q in v], abs=.006)
