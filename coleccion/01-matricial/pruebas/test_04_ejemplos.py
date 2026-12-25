"""Capítulo 4: valores impresos en los ejemplos y ejercicios."""
import numpy as np
import pytest
from scipy.optimize import brentq, minimize_scalar
from armadura import ensamblar, mecanismos, resolver, rigidez_barra
from test_04_teoria import APT, BT, EAT, TRI, anillo

ap = pytest.approx
FIJOS = {(n, d): 0 for n in (1, 2) for d in (0, 1)}


def test_barra_espacial():
    k, n, L = rigidez_barra((0, 0, 0), (2000, 3000, 6000), 200*1715)
    ui, uj = np.array([.3, -.2, 0]), np.array([1, .5, -1.4])
    assert k[:3, :3] == ap(np.array([[4, 6, 12], [6, 9, 18], [12, 18, 36]]))
    assert (k @ np.r_[ui, uj])[3:] == ap([-9.8, -14.7, -29.4]) and 49*n @ (uj - ui) == ap(-34.3)
    assert np.linalg.norm([2000.7, 3000.7, 5998.6]) == ap(6999.3002, abs=1e-4)
    assert np.linalg.norm(uj - ui) == ap(1.71, abs=.006)


def test_mensula():
    X = [(0, 0), (0, 3000), (4000, 0), (4000, 3000)]
    u, r, s = resolver(X, [(1, 3), (2, 4), (3, 4), (1, 4)], [200e3, 200e3, 120e3, 250e3],
                       {(3, 1): -30}, FIJOS)
    assert u[2:].ravel() == ap([0, -3.483, .8, -2.733], abs=5e-4)
    assert s == ap([0, 40, 30, -50]) and r[:2].ravel() == ap([40, 30, -40, 0])
    assert 15*-u[2, 1] == ap(52.25, abs=.005)


def test_calor():
    u, _, s = resolver(TRI, BT, EAT, {}, APT, [2.88, 0, 0])
    assert u[1:].ravel() == ap([2.88, 0, 1.44, -1.92]) and s == ap([0]*3, abs=1e-9)
    s = resolver(TRI, BT, EAT, {}, {**APT, (2, 0): 0}, [2.88, 0, 0])[2]
    assert s == ap([-57.6, 0, 0]) and (5000**2 - 4001.44**2)**.5 == ap(2998.08, abs=.005)


def rodillo(b):
    K = ensamblar(TRI, BT, EAT)[2:, 2:]
    A = np.zeros((4, 3)); A[0, 0], A[1, 0], A[2, 1], A[3, 2] = np.cos(b), np.sin(b), 1, 1
    q = np.linalg.solve(A.T @ K @ A, [0, 16, -48])
    u = A @ q
    return A.T @ K @ A, q, u, K @ u


def test_apoyo_inclinado():
    Kq, q, u, f = rodillo(np.arctan(.75))
    assert Kq[0] == ap([15.936, -8.96, 6.72]) and q == ap([1.0938, .5039, -1.9219], abs=6e-5)
    assert 20*u[0] == ap(17.5) and f[:2] == ap([-22.5, 30])
    for b in (.2, .6, 1., 1.3):                       # ejercicio de la pendiente
        _, _, u, f = rodillo(b)
        assert 20*u[0] == ap(40 - 30*np.tan(b)) and np.hypot(*f[:2]) == ap(30/np.cos(b))
    assert np.degrees(np.arctan(4/3)) == ap(53.1, abs=.05)


def tripode(H=0, Hy=0):
    X = [(2000, 3000, 0), (-2000, 3000, 0), (0, -2500, 0), (0, 0, 6000)]
    return resolver(X, [(1, 4), (2, 4), (3, 4)], [343e3, 343e3, 42.25*6500],
                    {(4, 0): H, (4, 1): Hy, (4, 2): -90}, {(n, d): 0 for n in (1, 2, 3) for d in range(3)})


def test_tripode():
    u, r, s = tripode(8)
    assert u[3] == ap([1, -.8678, -1.0021], abs=5e-5) and s == ap([-37.9, -9.9, -53.2], abs=.05)
    assert r[2, 2] == ap(270/5.5) and tripode(13.636)[2][1] == ap(0, abs=.01)
    assert tripode(0, 45)[2][2] == ap(0, abs=1e-9) and tripode(0, -37.5)[2][:2] == ap([0, 0], abs=1e-9)
    assert 24.25/2178 == ap(.011, abs=2e-4)


def test_cruz():
    X, b = [(0, 0), (4000, 0), (0, 3000), (4000, 3000)], [(1, 3), (2, 4), (3, 4), (1, 4), (2, 3)]
    E = [600e3, 600e3, 400e3, 100e3, 100e3]
    u, r, s = resolver(X, b, E, {(3, 0): 60}, FIJOS)
    assert u[2:].ravel() == ap([2.569, .119, 2.287, -.106], abs=6e-4)
    assert s == ap([23.8, -21.2, -28.3, 35.3, -39.7], abs=.06)
    u, r, s = resolver(X, b[:4], E[:4], {(3, 0): 60}, FIJOS)
    assert u[2, 0] == ap(5.456, abs=5e-4) and s == ap([0, -45, -60, 75], abs=1e-9)
    assert 60/12.8/5.456 == ap(.86, abs=.005) and 60/25.6 == ap(2.344, abs=5e-4)


def pratt(howe=False):
    X = [(3000*i, 0) for i in range(7)] + [(3000*i, 4000) for i in range(1, 6)]
    b = [(i, i + 1) for i in range(1, 7)] + [(i, i + 1) for i in range(8, 12)]
    b += [(i + 1, i + 7) for i in range(1, 6)] + [(1, 8), (7, 12)]
    b += [(2, 9), (3, 10), (5, 10), (6, 11)] if howe else [(8, 3), (9, 4), (11, 4), (12, 5)]
    return X, b, [600e3]*10 + [300e3]*5 + [600e3]*2 + [300e3]*4


APO = {(1, 0): 0, (1, 1): 0, (7, 1): 0}
C40 = {(i, 1): -40 for i in range(2, 7)}


def test_pratt():
    u, r, s = resolver(*pratt(), C40, APO)
    f = dict(zip(pratt()[1], s))
    assert [f[k] for k in ((1, 2), (3, 4), (8, 9), (9, 10), (1, 8), (8, 3), (9, 4), (2, 8), (3, 9), (4, 10))] \
        == ap([75, 120, -120, -135, -125, 75, 25, 40, -20, 0], abs=1e-9)
    assert -u[1:4, 1] == ap([3.80, 6.24, 7.53], abs=.005)
    n = resolver(*pratt(), {(4, 1): -1}, APO)[2]
    X, b, E = pratt(); L = [np.hypot(*np.subtract(X[j-1], X[i-1])) for i, j in b]
    p = n*s*L/E
    assert p[:10].sum() == ap(3.881, abs=5e-4) and p[10:].sum() == ap(3.652, abs=5e-4)
    assert p[17:].sum()/2 == ap(1.04, abs=.005)
    assert 5*.04/3*18000**4/(384*200*2.4e10) == ap(3.80, abs=.005)
    d = np.zeros(21); d[6:10] = 2
    u, _, s = resolver(*pratt(), {}, APO, d)
    assert u[1:4, 1] == ap([3, 6, 7.5]) and s == ap([0]*21, abs=1e-8)


def test_howe():
    u, _, s = resolver(*pratt(True), C40, APO)
    assert s[17:] == ap([-75, -25, -25, -75]) and s[10:13] == ap([100, 60, 40]) and -u[3, 1] == ap(9.93, abs=.005)


def test_rebajada():
    b, h, EA = 4000., 400., 2e5; L = np.hypot(b, h)
    P = lambda w: 2*EA*(L - np.hypot(b, h - w))/L*(h - w)/np.hypot(b, h - w)
    k = 2*EA*h*h/L**3
    assert k == ap(.985, abs=5e-4) and 30/k == ap(30.5, abs=.05)
    assert brentq(lambda w: P(w) - 30, 0, 100) == ap(34.8, abs=.05)
    m = minimize_scalar(lambda w: -P(w), bounds=(0, 300), method="bounded")
    assert -m.fun == ap(76.2, abs=.05) and m.x == ap(169, abs=.6)
    assert 2/27**.5*EA*.001 == ap(77, abs=.05) and EA*h*h*(2/3)/(2*b*b) == ap(667, abs=.5)
    h = b*(90*27**.5/2/EA)**(1/3)
    assert h == ap(421, abs=.5) and 30*b**3/(2*EA*h*h) == ap(27, abs=.05)
    assert brentq(lambda w: EA/b**3*(h - w)*(h*h - (h - w)**2) - 30, 0, 100) == ap(30.2, abs=.05)


XQ = [(3000, 3000, 0), (-3000, 3000, 0), (-3000, -3000, 0), (3000, -3000, 0),
      (1500, 0, 1000), (0, 1500, 1000), (-1500, 0, 1000), (0, -1500, 1000)]
BQ = [(1, 5), (4, 5), (1, 6), (2, 6), (2, 7), (3, 7), (3, 8), (4, 8), (5, 6), (6, 7), (7, 8), (8, 5), (5, 7)]
EQ = [240e3]*8 + [160e3]*5
AQ = {(n, d): 0 for n in range(1, 5) for d in range(3)}
SIM = {(n, 2): -20 for n in range(5, 9)}
ASI = {**SIM, (5, 2): -32}


def test_quiosco_mecanismo():
    m = mecanismos(ensamblar(XQ, BQ[:12], EQ[:12])[12:, 12:])
    assert m.shape[1] == 1
    assert (m[:, 0]/m[0, 0]) == ap([1, 0, 1.5, 0, -1, -1.5, -1, 0, 1.5, 0, 1, -1.5], abs=1e-8)
    with pytest.raises(ValueError):
        resolver(XQ, BQ[:12], EQ[:12], SIM, AQ)


def test_quiosco_corregido():
    u, r, s = resolver(XQ, BQ, EQ, SIM, AQ)
    assert s == ap([-35]*8 + [-21.21]*4 + [0], abs=.005) and abs(r[:4, :2]) == ap(45)
    u, r, s = resolver(XQ, BQ, EQ, {(5, 2): -12}, AQ)
    assert s == ap([-21, -21, 5.25, -5.25, 0, 0, -5.25, 5.25, -6.36, 6.36, 6.36, -6.36, -9], abs=.005)
    u, r, s = resolver(XQ, BQ, EQ, ASI, AQ)
    assert s[[0, 2, 3, 4, 8, 9]] == ap([-56, -29.8, -40.3, -35, -27.6, -14.8], abs=.06)
    assert -u[:, 2].min() == ap(3.30, abs=.005) and r[:4, 2] == ap([24.5, 21.5, 21.5, 24.5])
    w = np.linalg.eigvalsh(ensamblar(XQ, BQ, EQ)[12:, 12:])
    assert w[[0, -1]] == ap([6.1, 251.6], abs=.05) and w[-1]/w[0] == ap(41, abs=.5)
    I = 1200*85**2/8
    assert np.pi**2*200*I/3500**2 == ap(175, abs=.5)


@pytest.mark.parametrize("e,U,lam", [(5, 161, 1.3e-5), (10, 40.4, 5.2e-5), (20, 10.1, 2.1e-4), (50, 1.63, 1.3e-3)])
def test_quiosco_imperfecto(e, U, lam):
    X = [list(x) for x in XQ]; X[4][1] += e
    u, _, s = resolver(X, BQ[:12], EQ[:12], ASI, AQ)
    assert abs(u).max()/1e3 == ap(U, rel=.005)
    assert np.linalg.eigvalsh(ensamblar(X, BQ[:12], EQ[:12])[12:, 12:])[0] == ap(lam, rel=.02)
    us, _, ss = resolver(X, BQ[:12], EQ[:12], SIM, AQ)
    assert abs(us).max() == ap(4.1, abs=.05)
    if e == 10:
        assert abs(s).max() > 1900 and abs(ss).max() < 36


def test_quiosco_temperatura_y_asiento():
    L = [np.linalg.norm(np.subtract(XQ[j-1], XQ[i-1])) for i, j in BQ]
    u, _, s = resolver(XQ, BQ, EQ, {}, AQ, 12e-6*30*np.array(L))
    assert s == ap([0]*13, abs=1e-8) and u[4] == ap([.54, 0, 5.22])
    s = resolver(XQ, BQ, EQ, {}, {**AQ, (1, 2): -10})[2]
    assert s == ap(np.r_[29.4*np.array([1, -1, 1, -1, -1, 1, 1, -1]), 35.6*np.array([-1, 1, -1, 1]), 0], abs=.05)


def test_ejercicios_sueltos():
    k = rigidez_barra((0, 0, 0), (2, 4, 4), 270.)[0]
    assert k[3:, 3:] @ [.6, .3, -.9] == ap([-3, -6, -6]) and k[0, :3] == ap([5, 10, 10])
    u, r, s = resolver(TRI, BT, EAT, {(3, 0): 16}, APT)
    assert u[1:].ravel() == ap([.4, 0, .5125, -.2667], abs=5e-5) and s == ap([8, 10, -10])
    assert r[:2].ravel() == ap([-16, -6, 0, 6])
    X, b = anillo(6)                                 # barra diametral en el hexágono
    for par, m in (((7, 10), 1), ((7, 9), 0)):
        assert mecanismos(ensamblar(X, b + [par], [1.]*19)[18:, 18:]).shape[1] == m
    X = np.c_[np.array(pratt()[0]), np.zeros(12)]
    m = mecanismos(ensamblar(X, pratt()[1], pratt()[2])).shape[1]
    assert m == 3 + 12                               # 3 rígidos en el plano y n_n fuera de él
