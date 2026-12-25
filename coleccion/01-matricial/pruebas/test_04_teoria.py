"""Capítulo 4: resultados teóricos y caso conductor."""
import numpy as np
import pytest
import sympy as sp
from armadura import ensamblar, mecanismos, resolver, rigidez_barra
from dual import armadura_plana

ap = pytest.approx
TRI = [(0, 0), (8000, 0), (4000, 3000)]
BT, EAT = [(1, 2), (1, 3), (2, 3)], [160e3, 200e3, 200e3]
APT = {(1, 0): 0, (1, 1): 0, (2, 1): 0}


def test_cosenos_y_proyector():
    n = np.array([2, 3, 6])/7
    assert np.degrees(np.arccos(n)) == ap([73.4, 64.6, 31.0], abs=.05)
    m = np.array([.8, .6]); P = np.outer(m, m)
    assert P == ap(np.array([[.64, .48], [.48, .36]]))
    assert P @ [1, 0] == ap([.64, .48]) and P @ [-.6, .8] == ap([0, 0])


def test_transformacion_simbolica():
    c, s, k = sp.symbols("c s k")
    R = sp.Matrix([[c, s], [-s, c]]); T = sp.diag(R, R)
    kl = k*sp.Matrix([[1, 0, -1, 0], [0]*4, [-1, 0, 1, 0], [0]*4])
    b = sp.Matrix([-c, -s, c, s])
    assert sp.expand(T.T*kl*T - k*b*b.T) == sp.zeros(4)


@pytest.mark.parametrize("g", [2, 3])
def test_propiedades_barra(g):
    x = np.random.default_rng(g).normal(size=(2, g))
    k, n, L = rigidez_barra(*x, 7.)
    k2 = rigidez_barra(x[1], x[0], 7.)[0]
    assert np.linalg.matrix_rank(k) == 1 and np.trace(k) == ap(14/L) and k2 == ap(k)


def test_conductor():
    K = ensamblar(TRI, BT, EAT)
    assert K == ap(np.array([
        [45.6, 19.2, -20, 0, -25.6, -19.2], [19.2, 14.4, 0, 0, -19.2, -14.4],
        [-20, 0, 45.6, -19.2, -25.6, 19.2], [0, 0, -19.2, 14.4, 19.2, -14.4],
        [-25.6, -19.2, -25.6, 19.2, 51.2, 0], [-19.2, -14.4, 19.2, -14.4, 0, 28.8]]))
    assert np.trace(K) == ap(200)
    u, r, s = resolver(TRI, BT, EAT, {(3, 0): 16, (3, 1): -48}, APT)
    assert u[1:].ravel() == ap([2, 0, 1.3125, -3]) and s == ap([40, -30, -50])
    assert r[:2].ravel() == ap([-16, 18, 0, 30])
    D = -.6*u[2, 0] + .8*u[2, 1]                      # momentos secundarios
    assert D == ap(-3.19, abs=.005) and 3*200e3*abs(D)/5000/50 == ap(7.7, abs=.06)


def test_ensamblaje_igual_a_BSB():
    todos = [(n, d) for n in (1, 2, 3) for d in (0, 1)]
    B, L = armadura_plana(TRI, BT, todos)
    assert B.T @ np.diag(np.array(EAT)/L) @ B == ap(ensamblar(TRI, BT, EAT))


def test_invariancia():
    a = .7; Q = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    K, K2 = ensamblar(TRI, BT, EAT), ensamblar(np.array(TRI) @ Q.T, BT, EAT)
    G = np.kron(np.eye(3), Q)
    assert K2 == ap(G @ K @ G.T) and np.linalg.eigvalsh(K2) == ap(np.linalg.eigvalsh(K), abs=1e-9)


def test_movimientos_rigidos():
    assert mecanismos(ensamblar(TRI, BT, EAT)).shape[1] == 3
    x = np.array([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1.)])
    b = [(i, j) for i in range(1, 5) for j in range(i + 1, 5)]
    assert mecanismos(ensamblar(x, b, [1.]*6)).shape[1] == 6


def anillo(n, R=4., a=2., h=1.):
    f = np.pi/n
    X = [(R*np.cos((2*k - 1)*f), R*np.sin((2*k - 1)*f), 0) for k in range(n)]
    X += [(a*np.cos(2*k*f), a*np.sin(2*k*f), h) for k in range(n)]
    b = [(k + 1, n + k + 1) for k in range(n)] + [((k + 1) % n + 1, n + k + 1) for k in range(n)]
    return X, b + [(n + k + 1, n + (k + 1) % n + 1) for k in range(n)]


@pytest.mark.parametrize("n", range(3, 11))
def test_anillo_poligonal(n):
    X, b = anillo(n)
    m = mecanismos(ensamblar(X, b, [1.]*3*n)[3*n:, 3*n:])
    assert m.shape[1] == (n + 1) % 2
    if n % 2 == 0:
        v = m[:, 0].reshape(n, 3); e = np.array(X)[n:, :2]/2
        rho = (v[:, :2]*e).sum(1)
        assert rho == ap(rho[0]*(-1.)**np.arange(n), abs=1e-7)
        assert v[:, 2] == ap(-(2 - 4*np.cos(np.pi/n))*rho, abs=1e-7)
