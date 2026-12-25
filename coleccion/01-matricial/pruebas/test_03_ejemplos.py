"""Capítulo 3: valores impresos en los ejemplos resueltos."""
import numpy as np
import pytest
import sympy as sp
from dual import (armadura_plana, base_estatica, flexibilidad, redundancia,
                  rigidez, viga_continua)
from test_03_teoria import panel

ap = pytest.approx
B3 = np.array([[.6, -.8], [0, -1], [-.6, -.8]])
C3 = np.diag([.05, .025, .05])


def integrador():
    xy = [(0, 0), (0, 3), (4, 0), (4, 3), (8, 0), (8, 3)]
    b = [(1, 3), (3, 5), (2, 4), (4, 6), (3, 4), (5, 6), (1, 4), (2, 3), (3, 6), (4, 5)]
    B, L = armadura_plana(xy, b, [(n, d) for n in (3, 4, 5, 6) for d in (0, 1)])
    A = np.array([2000.]*4 + [1000]*6)
    f = np.zeros(8); f[[3, 7]] = -60
    d0 = np.zeros(10); d0[7] = -3
    return B, np.diag(1e3*L/(200*A)), f, d0, A


def test_tres_barras():
    f = np.array([0, -100.]); d = np.array([0, -1., 0])
    B, L = armadura_plana([(-3, 4), (0, 4), (3, 4), (0, 0)], [(1, 4), (2, 4), (3, 4)], [(4, 0), (4, 1)])
    assert B == ap(B3)
    for u, s in (rigidez(B3, C3, f), flexibilidad(B3, C3, f, [1])[:0:-1]):
        assert s == ap([24.39, 60.98, 24.39], abs=.005) and u[1] == ap(-1.524, abs=5e-4)
    u, s = rigidez(B3, C3, 0*f, d)
    assert s == ap([-9.76, 15.61, -9.76], abs=.005) and u[1] == ap(.610, abs=5e-4)
    assert redundancia(B3, C3)[1, 1] == ap(.390, abs=5e-4) and .025*s[1] == ap(.390, abs=5e-4)


def test_cabezal_vertical():
    x = np.array([-1.8, -.6, .6, 1.8])
    N, M = np.array([[1, -1], [1, 1.2]]).T @ [900, 600]
    assert (N, M) == ap((1500, -180))
    u, s = rigidez(np.c_[x**0, x], np.eye(4)/2e5, np.array([N, M]))
    assert u == ap([1.875e-3, -1.25e-4]) and s == ap([420, 390, 360, 330])
    assert s == ap(N/4 + M*x/7.2)


def test_barras_alineadas():
    from scipy.optimize import brentq
    L, EA, P = 4., 2e4, 2.
    F = lambda w: 2*EA*(np.hypot(L, w) - L)/L*w/np.hypot(L, w) - P
    w = brentq(F, 1e-3, 1)
    assert w == ap(.186, abs=5e-4) and L*(P/EA)**(1/3) == ap(.186, abs=5e-4)
    assert EA*(w/L)**2/2 == ap(21.5, abs=.1)


def test_diagonal_caliente():
    B, C, L = panel()
    d = np.zeros(6); d[4] = 12e-6*30*L[4]*1e3
    assert d[4] == ap(1.527, abs=5e-4)
    x, s, u = flexibilidad(B, C, np.zeros(5), [5], d)
    assert s == ap([14.91]*4 + [-21.09]*2, abs=.005)
    assert u == ap([.224, 1.304, .224, 1.080, .224], abs=6e-4)
    assert rigidez(B, C, np.zeros(5), d)[1] == ap(s)
    assert rigidez(B, C, np.zeros(5), 12e-6*30*L*1e3)[1] == ap(np.zeros(6), abs=1e-9)
    assert 72/np.sqrt(2) == ap(50.91, abs=.005) and -s[4]/72 == ap(.29, abs=.005)


def test_viga_de_tres_tramos():
    M = {}
    for caso, w, v in (("w", 24, 0), ("d", 0, -.01), ("t", 24, -.01)):
        B, C, d0 = viga_continua([6, 8, 6], 6e4, [w]*3, [0, v, 0, 0])
        u, s = rigidez(B, C, np.zeros(4), d0)
        M[caso] = s[1], s[3]
        if caso == "w":
            assert u[1:3] == ap([-4.444e-4, 4.444e-4], abs=1e-7)
            assert s[2] == ap(121.33, abs=.005)
    assert M["w"] == ap((-121.33, -121.33), abs=.005)
    assert M["d"] == ap((45.83, -29.17), abs=.005) and M["t"] == ap((-75.5, -150.5), abs=.01)
    assert 150.5/121.33 == ap(1.24, abs=.005)
    F = np.array([[14/3, 4/3], [4/3, 14/3]])
    assert np.linalg.solve(F, [-728, -728]) == ap(M["w"]) and np.linalg.det(F) == ap(20)
    assert np.linalg.solve(F, [175, -75]) == ap(M["d"])


def test_sensibilidad_de_redundantes():
    x, b, l, EI, w = sp.symbols("x b l EI w", positive=True)
    v = b*x*(l**2 - b**2 - x**2)/(6*EI*l)
    assert sp.simplify(sp.diff(v, x, 2) + b*x/(l*EI)) == 0
    A = np.array([[8, 7], [7, 8]])/18
    assert [float(v.subs({x: 1, b: q, l: 3, EI: 1})) for q in (2, 1)] == ap(list(A[0]))
    assert np.linalg.cond(A) == ap(15) and np.linalg.solve(A, [11/12]*2) == ap([1.1, 1.1])
    e = np.array([1.0036364, .9927273])
    assert 11/12*e == ap([.92, .91], abs=1e-6)
    R = np.linalg.solve(A, 11/12*e)
    assert R == ap([1.188, 1.008], abs=5e-4) and R/1.1 - 1 == ap([.080, -.084], abs=5e-4)
    M = np.linalg.solve([[4, 1], [1, 4]], -.5*e)
    assert M == ap([-.1007, -.0989], abs=5e-5) and M/-.1 - 1 == ap([.007, -.011], abs=5e-4)


def test_pilotes_inclinados():
    x = np.array([-1.8, -.6, .6, 1.8]); n = np.array([0, -1, 1, 0])/np.sqrt(10); c = np.sqrt(1 - n**2)
    B, C, f = np.c_[n, c, -c*x], np.eye(4)/2e5, np.array([100., 1900, 0])
    assert B.T @ B*2e5 == ap(np.array([[4e4, 0, -7.2e4], [0, 7.6e5, 0], [-7.2e4, 0, 1425600]]), abs=1e-6)
    u, s = rigidez(B, C, f)
    assert u == ap([2.75e-3, 2.5e-3, 1.3889e-4], rel=1e-4)
    assert s == ap([550, 316.2, 632.5, 450], abs=.05)
    assert base_estatica(B, [3])[1][:, 0] == ap([1, -1.0541, -1.0541, 1], abs=5e-5)
    assert flexibilidad(B, C, f, [3])[0][0] == ap(450)


def test_ajuste_deliberado():
    f = np.array([0, -100.]); A = np.array([500, 800, 500])
    d0 = (60.9756 - 50)*.0640625
    assert d0 == ap(.703, abs=5e-4)
    u, s = rigidez(B3, C3, f, np.array([0, d0, 0]))
    assert s/A*1e3 == ap([62.5]*3, abs=.01) and u[1] == ap(-1.953, abs=5e-4)
    assert 250/76.2195*100 == ap(328, abs=.05) and 400/328 == ap(1.22, abs=.005)
    s = rigidez(B3, C3, 4*f, np.array([0, 4*d0, 0]))[1]
    assert s/A*1e3 == ap([250]*3, abs=.02) and 4*d0 == ap(2.81, abs=.005)


def test_integrador():
    B, C, f, d0, A = integrador()
    G0, G = base_estatica(B, [7, 9])
    assert G0 @ f == ap([-80, 0, 240, 80, 60, 0, -200, 0, -100, 0], abs=1e-9)
    assert G.T @ C @ G == ap(np.array([[.0682, .0054], [.0054, .0736]]))
    assert G.T @ C @ G0 @ f == ap([-6.82, -3.68])
    carga = [-157.28, -34.33, 162.72, 45.67, -23.71, -25.75, -103.40, 96.60, -57.09, 42.91]
    mont = [-35.40, 2.60, -35.40, 2.60, -24.60, 1.95, 44.25, 44.25, -3.25, -3.25]
    total = [-192.68, -31.73, 127.32, 48.27, -48.31, -23.80, -59.15, 140.85, -60.33, 39.67]
    esf = [-96.3, -15.9, 63.7, 24.1, -48.3, -23.8, -59.2, 140.8, -60.3, 39.7]
    punta = []
    for F, D, esperado in ((f, 0*d0, carga), (0*f, d0, mont), (f, d0, total)):
        x, s, u = flexibilidad(B, C, F, [7, 9], D)
        u2, s2 = rigidez(B, C, F, D)
        assert s == ap(esperado, abs=.006)
        assert s == ap(s2, abs=1e-9) and u == ap(u2, abs=1e-9)
        punta.append(-u[7])
    assert s/A*1e3 == ap(esf, abs=.06)
    assert punta == ap([13.38, -2.51, 10.86], abs=.006)
    r = np.diag(redundancia(B, C))
    assert r == ap([.094, .087, .094, .087, .142, .074, .369, .369, .342, .342], abs=6e-4)
    assert 3*s[2] + 2.4*s[7] == ap(720)
    e1 = np.zeros(10); e1[0] = -3
    s1 = rigidez(B, C, 0*f, e1)[1]
    assert s1[0] == ap(28.3, abs=.05) and s1[7] == ap(-35.4, abs=.05)
