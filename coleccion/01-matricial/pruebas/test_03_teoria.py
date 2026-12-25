"""Capítulo 3: teoremas y números de la parte teórica."""
import numpy as np
import pytest
import sympy as sp
from dual import (armadura_plana, base_estatica, flexibilidad, redundancia,
                  rigidez, vigas_continuas_condicion)

ap = pytest.approx
r2 = 1/np.sqrt(2)
XY = [(0, 0), (3, 0), (3, 3), (0, 3)]
BARRAS = [(1, 2), (2, 3), (4, 3), (1, 4), (1, 3), (2, 4)]
LIBRES = [(2, 0), (3, 0), (3, 1), (4, 0), (4, 1)]


def panel():
    B, L = armadura_plana(XY, BARRAS, LIBRES)
    return B, np.diag(1e3*L/200000), L


def al_azar(semilla):
    """Estructura estable genérica, con cargas y deformaciones impuestas."""
    a = np.random.default_rng(semilla)
    n = a.integers(2, 6); m = n + a.integers(1, 4)
    return (a.normal(size=(m, n)), np.diag(a.uniform(.2, 3, m)),
            a.normal(size=n), a.normal(size=m), m, n)


def test_lema_ortogonal_y_condicion():
    A = np.array([[1, 0], [0, 1], [1, 1.]])
    assert A.T @ [1, 1, -1] == ap([0, 0]) and A @ [2, 3] == ap([2, 3, 5])
    M = np.array([[1, .99], [.99, 1]])
    assert np.linalg.cond(M) == ap(199) and M @ [1, 1] == ap([1.99, 1.99])
    assert M @ [2, 0] == ap([2, 1.98])
    for s in range(20):
        a = np.random.default_rng(s); X = a.normal(size=(4, 4)); A = X.T @ X + .1*np.eye(4)
        x, dx = a.normal(size=4), a.normal(size=4)
        n = np.linalg.norm
        assert n(dx)/n(x) <= np.linalg.cond(A)*n(A @ dx)/n(A @ x)*(1 + 1e-9)


def test_alargamiento_de_una_barra():
    L, u, v, t = sp.symbols("L u v t", positive=True)
    k = sp.symbols("k")
    d = sp.sqrt((L*sp.cos(k) + t*u)**2 + (L*sp.sin(k) + t*v)**2) - L
    assert sp.simplify(sp.diff(d, t).subs(t, 0) - sp.cos(k)*u - sp.sin(k)*v) == 0
    assert 10**2/(2*4000) == ap(.0125)


def test_panel_matriz_autotension_y_encaje():
    B, C, L = panel()
    assert B == ap(np.array([[1, 0, 0, 0, 0], [0, 0, 1, 0, 0], [0, 1, 0, -1, 0],
                             [0, 0, 0, 0, 1], [0, r2, r2, 0, 0], [r2, 0, 0, -r2, r2]]))
    g = np.array([-r2]*4 + [1, 1])
    assert B.T @ g == ap(np.zeros(5), abs=1e-12)
    assert np.linalg.matrix_rank(B) == 5
    assert g @ L == ap(0, abs=1e-12)                       # dilatación uniforme
    assert B[:4] @ [0, 1, 0, 1, 0] == ap(np.zeros(4))      # mecanismo


def test_panel_con_carga():
    B, C, L = panel()
    f = np.array([0, 60., 0, 0, 0])
    x, s, u = flexibilidad(B, C, f, [5])
    assert x[0] == ap(-33.64, abs=.005)
    assert s == ap([23.79, -36.21, 23.79, 23.79, 51.21, -33.64], abs=.005)
    assert u == ap([.357, 2.080, -.543, 1.723, .357], abs=6e-4)
    G0, G = base_estatica(B, [5])
    assert (G.T @ C @ G)[0, 0] == ap(.07243, abs=5e-6)
    assert (G.T @ C @ G0 @ f)[0] == ap(2.4364, abs=5e-5)
    R = np.diag(redundancia(B, C))
    assert R == ap([.1036]*4 + [.2929]*2, abs=5e-5)


@pytest.mark.parametrize("semilla", range(15))
def test_equivalencia_y_eleccion(semilla):
    B, C, f, d0, m, n = al_azar(semilla)
    u, s = rigidez(B, C, f, d0)
    for red in (list(range(m - n)), list(range(n, m))):
        x, s2, u2 = flexibilidad(B, C, f, red, d0)
        assert s2 == ap(s, abs=1e-7) and u2 == ap(u, abs=1e-7)
        G0, G = base_estatica(B, red)
        assert B.T @ G0 == ap(np.eye(n), abs=1e-8) and B.T @ G == ap(0*G[:n], abs=1e-8)
        Z = G @ np.linalg.solve(G.T @ C @ G, G.T)
        S = np.linalg.inv(C); K = B.T @ S @ B
        assert Z == ap(S - S @ B @ np.linalg.solve(K, B.T @ S), abs=1e-7)
        assert np.linalg.inv(K) == ap(G0.T @ (C - C @ Z @ C) @ G0, abs=1e-6)


@pytest.mark.parametrize("semilla", range(8))
def test_redundancia(semilla):
    B, C, f, _, m, n = al_azar(semilla)
    k = 1/np.diag(C); r = np.diag(redundancia(B, C))
    assert r.min() >= -1e-12 and r.max() <= 1 + 1e-12 and r.sum() == ap(m - n)
    for e in range(m):
        h = 1e-6*k[e]; s = []
        for q in (-h, h):
            kk = k.copy(); kk[e] += q
            s.append(rigidez(B, np.diag(1/kk), f)[1][e])
        assert (s[1] - s[0])/(2*h)*k[e]/((s[0] + s[1])/2) == ap(r[e], abs=1e-5)


def test_redundancia_nula_es_barra_critica():
    # barra 1 isostática en serie con dos barras en paralelo
    B = np.array([[1., 0], [-1, 1], [-1, 1]])
    r = np.diag(redundancia(B, np.eye(3)))
    assert r == ap([0, .5, .5], abs=1e-12)
    assert np.linalg.matrix_rank(B[1:]) == 1 and np.linalg.matrix_rank(B[:2]) == 2


@pytest.mark.parametrize("semilla", range(8))
def test_energia_complementaria_y_cotas(semilla):
    B, C, f, d0, m, n = al_azar(semilla)
    G0, G = base_estatica(B, list(range(n, m)))
    a = np.random.default_rng(99 + semilla)
    P = lambda s, d: s @ C @ s/2 + d @ s
    s, sf = rigidez(B, C, f, d0)[1], rigidez(B, C, f)[1]
    K = B.T @ np.linalg.inv(C) @ B; U = P(sf, 0*d0)
    for _ in range(10):
        y, w = a.normal(size=m - n), a.normal(size=n)
        assert P(s + G @ y, d0) > P(s, d0)
        assert f @ w - w @ K @ w/2 <= U <= P(G0 @ f + G @ y, 0*d0) + 1e-9


def test_factor_de_rigidez():
    B, C, f, d0, *_ = al_azar(3)
    assert rigidez(B, C/2, f)[1] == ap(rigidez(B, C, f)[1])
    assert rigidez(B, C/2, 0*f, d0)[1] == ap(2*rigidez(B, C, 0*f, d0)[1])
    assert rigidez(B, C/2, 0*f, d0)[0] == ap(rigidez(B, C, 0*f, d0)[0])


def test_condicion_de_vigas_y_tabla_de_incognitas():
    reac, mom, giros = vigas_continuas_condicion(20)
    assert reac == ap(7.7e4, rel=.01) and mom < 3 and giros < 4
    assert vigas_continuas_condicion(20)[0]/vigas_continuas_condicion(10)[0] == ap(16, rel=.1)
    assert 3*(40 + 30) - 3*40 == 90 and 3*3 - 3*2 == 3 and 20 - 11 == 9
