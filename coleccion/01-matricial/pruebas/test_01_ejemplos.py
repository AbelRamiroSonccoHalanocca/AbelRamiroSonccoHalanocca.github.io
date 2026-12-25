"""Capítulo 1: valores impresos en los ejemplos resueltos."""
import numpy as np
import pytest
import sympy as sp
from edificio import cadena, columna, diagonal
from matricial import diagnostico, ensamblar, resolver
from pilote import discreto, rigidez_exacta

ap = pytest.approx
RED = [(1, 2, 200), (2, 3, 100), (1, 3, 150), (3, 4, 250), (2, 4, 50)]
FIJOS = {1: 0, 4: 0}


def cerca(a, b, tol=6e-4):
    assert np.allclose(a, b, atol=tol, rtol=0), (a, b)


def test_barra_escalonada():
    k1, k2 = 200*900/1200, 200*400/800
    assert (k1, k2) == (150, 100)
    u, r, s = resolver(3, [(1, 2, k1), (2, 3, k2)], {2: 75}, {1: 0, 3: 0})
    cerca(u, [0, .3, 0]); cerca(s, [45, -30]); cerca(r, [-45, 0, -30])
    cerca([s[0]*1e3/900, s[1]*1e3/400], [50, -75])
    assert 75*u[1]/2 == ap(11.25)


def test_tirante():
    u, _, s = resolver(4, [(1, 2, 300), (2, 3, 200), (3, 4, 100)], {2: 10, 3: 20, 4: 30}, {1: 0})
    cerca(u, [0, .2, .45, .75]); cerca(s, [60, 50, 30])


def test_portico_con_diagonal():
    kc, kd = columna(25e9, .3**4/12, 3)/1e6, diagonal(200e9, 500e-6, 4, 3)/1e6
    cerca([kc, kd], [7.5, 12.8])
    assert 60/(2*kc) == ap(4.0)
    u = 60/(2*kc + kd)
    cerca(u, 2.158); cerca([kd*u, kd*u/.8, 2*kc*u], [27.6, 34.5, 32.4], .05)
    cerca(200*500*u*.8/5000, 34.5, .05)


def test_red():
    cerca(ensamblar(4, RED), [[350, -200, -150, 0], [-200, 350, -100, -50], [-150, -100, 500, -250], [0, -50, -250, 300]])
    u, r, s = resolver(4, RED, {2: 40, 3: 130}, FIJOS)
    cerca(u, [0, .2, .3, 0]); cerca(s, [40, 10, 45, -75, -10]); cerca(r, [-85, 0, 0, -85])
    assert (40*u[1] + 130*u[2])/2 == ap(23.5)
    cerca(s**2/(2*np.array([e[2] for e in RED])), [4, .5, 6.75, 11.25, 1])
    assert diagnostico(4, RED, FIJOS) == {"hiperestaticidad": 3, "mecanismos": 0}


def test_asentamiento():
    el = [(1, 2, 300), (2, 3, 200), (3, 4, 100)]
    a, b = resolver(4, el, {2: 55}, FIJOS), resolver(4, el, {}, {1: 0, 4: 1.1})
    t = resolver(4, el, {2: 55}, {1: 0, 4: 1.1})
    cerca(a[0][1:3], [.15, .1]); cerca(a[2], [45, -10, -10])
    cerca(b[0][1:3], [.2, .5]); cerca(b[2], [60, 60, 60])
    cerca(t[0][1:3], [.35, .6]); cerca(t[2], [105, 50, 50])
    doble = [(i, j, 2*k) for i, j, k in el]
    cerca(resolver(4, doble, {2: 55}, FIJOS)[2], a[2])
    cerca(resolver(4, doble, {}, {1: 0, 4: 1.1})[2], 2*b[2])


def test_libre():
    K, u = ensamblar(3, [(1, 2, 100), (2, 3, 200)]), np.array([0, .3, .5])
    for c in (0, 2.7):
        cerca(K @ (u + c), [-30, -10, 40])
    M = np.column_stack([K, [-30, 10, 40]])
    assert np.linalg.matrix_rank(M) > np.linalg.matrix_rank(K)      # caso (b): incompatible
    _, r, s = resolver(3, [(1, 2, 100), (2, 3, 200)], {1: -30, 2: -10, 3: 40}, {1: 0})
    cerca(r, 0); cerca(s, [30, 40])


def test_diafragma():
    P, e, m, d = sp.symbols("P k_e k_m k_d", positive=True)
    D = e*m + d*(2*e + m)
    ue, um = P*(m + 4*d)/(4*D), P*(e + 2*d)/(2*D)
    K = sp.Matrix([[e + d, -d, 0], [-d, m + 2*d, -d], [0, -d, e + d]])
    assert sp.simplify(K*sp.Matrix([ue, um, ue]) - sp.Matrix([P/4, P/2, P/4])) == sp.zeros(3, 1)
    assert sp.simplify(ue.subs(d, 0) - P/(4*e)) == 0 and sp.simplify(um.subs(d, 0) - P/(2*m)) == 0
    for q in (ue, um):
        assert sp.simplify(sp.limit(q, d, sp.oo) - P/(2*e + m)) == 0
    u, _, s = resolver(4, [(1, 2, 30), (1, 3, 15), (1, 4, 30), (2, 3, 60), (3, 4, 60)], {2: 75, 3: 150, 4: 75}, {1: 0})
    cerca(u[1:], [3.864, 4.545, 3.864]); cerca(s[:4], [115.9, 68.2, 115.9, 40.9], .05)
    assert 100*s[1]/300 == ap(22.7, abs=.05)


def test_pilote():
    assert discreto(3, 4000, 12, 40)[0] == ap(1/339.08, rel=1e-5)
    K0 = rigidez_exacta(4000, 12, 40)
    cerca([K0, 1e3/K0, 1e3/339.08], [333.46, 2.999, 2.949], .006)
    err = [1/discreto(n, 4000, 12, 40)[0]/K0 - 1 for n in (3, 6, 12, 24, 48)]
    assert 100*err[0] == ap(1.7, abs=.05)
    assert all(3.9 < a/b < 4.1 for a, b in zip(err, err[1:]))
    assert K0/480 == ap(.69, abs=.006)
    z, l, L, u0 = sp.symbols("z lambda L u0", positive=True)
    u = u0*sp.cosh(l*(L - z))/sp.cosh(l*L)
    assert sp.simplify(u.diff(z, 2) - l**2*u) == 0 and u.diff(z).subs(z, L) == 0
    assert sp.simplify((-u.diff(z).subs(z, 0) - l*sp.tanh(l*L)*u0).rewrite(sp.exp)) == 0


def test_integrador():
    k = [8*columna(25e9, .4**4/12, h)/1e6 for h in (4, 3, 3, 3)]
    cerca(k, [80, 189.63, 189.63, 189.63], .005)
    F, f = {p + 1: 100*p for p in range(1, 5)}, np.array([0, 100, 200, 300, 400])
    u, _, s = resolver(5, cadena(k), F, {1: 0})
    d = np.diff(u)
    cerca(s, [1000, 900, 700, 400]); cerca(d, [12.5, 4.746, 3.691, 2.109]); cerca(u[1:], [12.5, 17.25, 20.94, 23.05], .006)
    assert [round(h/x) for h, x in zip((4e3, 3e3, 3e3, 3e3), d)] == [320, 632, 813, 1422]
    assert d[0]/u[4] == ap(.54, abs=.005) and f @ u/2 == ap(10100, abs=1)
    # (b)
    assert 22.5*5000/(200*.36) == ap(1562.5)
    kb = 2*diagonal(200e9, 1.6e-3, 3, 4)/1e6
    ub = resolver(5, cadena([k[0] + kb] + k[1:]), F, {1: 0})[0]
    cerca([kb, ub[1], ub[4], kb*ub[1], k[0]*ub[1]], [46.08, 7.931, 18.48, 365.5, 634.5], .05)
    N = 200*1600/5000*ub[1]*.6
    cerca([N, N*1e3/1600], [304.6, 190], .5)
    assert f @ ub/2 == ap(7815, abs=1)
    # (c): fórmula de actualización frente al sistema completo
    uc, _, sc = resolver(5, cadena(k) + [(1, 3, 40)], F, {1: 0})
    c = 1/k[0] + 1/k[1]
    assert 40*u[2]/(1 + 40*c) == ap(sc[4])
    cerca([sc[4], sc[0], uc[1], uc[2] - uc[1], uc[2], uc[4]], [403.2, 596.8, 7.46, 2.62, 10.08, 15.88], .05)
    assert f @ uc/2 == ap(6623, abs=1) == np.sum(sc**2/(2*np.array(k + [40])))
    # (d)
    A = 40e6/(diagonal(200e9, 1, 6, 7))*1e6
    assert A == ap(4354, abs=1)
    vb, vc = 2*1600e-6*5, A*1e-6*85**.5
    cerca([vb, vc, vc/vb], [.016, .0401, 2.51], .006)


def test_pilote_extrapolado():
    K3, K6 = (1/discreto(n, 4000., 12., 40.)[0] for n in (3, 6))
    K = K6 - (K3 - K6)/3
    assert K6 == pytest.approx(334.88, abs=5e-3) and K == pytest.approx(333.48, abs=5e-3)
    assert K/rigidez_exacta(4000., 12., 40.) - 1 == pytest.approx(6e-5, abs=1e-5)


def test_esfuerzos_escalonada_y_vertical_de_la_diagonal():
    assert 200e3*.3/1200 == pytest.approx(50) and 200e3*.3/800 == pytest.approx(75)
    assert 60*12.8/27.8/.8*.6 == pytest.approx(20.7, abs=.05)
