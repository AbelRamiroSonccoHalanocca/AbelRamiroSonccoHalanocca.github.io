"""Capítulo 5: teoremas y caso conductor."""
import numpy as np
import pytest
import sympy as sp
from viga import Viga, equivalentes, hermite, rigidez_viga

ap = pytest.approx
APC = {(1, 0): 0, (1, 1): 0, (2, 0): 0, (3, 0): 0}
QC = [[("q", -20, -20)], [("P", -80, 1.5)]]


def conductor(apoyos=APC, cargas=QC):
    return Viga([0, 6, 9], [18e3]*2, apoyos, cargas)


def test_hermite_y_rigidez():
    r, L = sp.symbols("r L", positive=True)
    N = sp.Matrix([1 - 3*r**2 + 2*r**3, L*r*(1 - r)**2, 3*r**2 - 2*r**3, L*r**2*(r - 1)])
    val = lambda f, a: f.subs(r, a)
    d = N.diff(r)/L
    C = sp.Matrix.hstack(val(N, 0), val(d, 0), val(N, 1), val(d, 1))
    assert sp.simplify(C - sp.eye(4)) == sp.zeros(4)
    assert sp.simplify(N[1] + L*N[2] + N[3] - L*r) == 0
    B = N.diff(r, 2)/L**2
    k = (B*B.T*L).applyfunc(lambda f: sp.integrate(sp.expand(f), (r, 0, 1)))
    assert np.array(k.subs(L, 3), float) == ap(rigidez_viga(1, 3.))
    assert hermite(1.2, 3.) == ap(np.array(N.subs({L: 3, r: .4}), float).ravel())
    w, P, a = 1, 1, sp.Rational(1, 3)
    I = lambda q: [sp.integrate(sp.expand(n*q*L), (r, 0, 1)) for n in N]
    assert I(1) == [L/2, L**2/12, L/2, -L**2/12]
    assert I(r) == [3*L/20, L**2/30, 7*L/20, -L**2/20]


def test_tabla_empotramiento():
    L, a, b, EI = 5., 2., 3., 7e3
    assert equivalentes([("P", -1, a)], EI, L) == ap(-np.array(
        [b*b*(3*a + b)/L**3, a*b*b/L**2, a*a*(a + 3*b)/L**3, -a*a*b/L**2]))
    assert equivalentes([("P", -1, L/2)], EI, L) == ap(-np.array([.5, L/8, .5, -L/8]))
    assert equivalentes([("q", -1, 0)], EI, L) == ap(-L*np.array([7/20, L/20, 3/20, -L/30]))
    assert equivalentes([("k", 1)], EI, L) == ap(EI*np.array([0, -1, 0, 1]))
    fijo = {(n, d): 0 for n in (1, 2) for d in (0, 1)}       # curvatura impuesta, bloqueada
    assert Viga([0, L], [EI], fijo | {}, [[("k", 1e-3)]], resortes={}).extremos(0) == ap([0, 7, 0, -7])


def test_estructura():
    L, EI = 3., 6e3
    B = np.array([[1/L, 1, -1/L, 0], [1/L, 0, -1/L, 1]])
    S = EI/L*np.array([[4, 2], [2, 4]])
    k = rigidez_viga(EI, L)
    assert k == ap(B.T @ S @ B) and np.linalg.matrix_rank(k) == 2
    assert np.linalg.eigvalsh(S) == ap([2*EI/L, 6*EI/L])


def test_caso_conductor():
    c = conductor()
    assert c.Kll == ap(np.array([[36e3, 12e3], [12e3, 24e3]])) and c.fl == ap([30, 30])
    assert c.u[[3, 5]] == ap([.5e-3, 1e-3])
    assert c.extremos(0) == ap([61.5, 63, 58.5, -54])
    assert c.extremos(1) == ap([58, 54, 22, 0], abs=1e-9)
    assert [c.reacciones[k] for k in APC] == ap([61.5, 63, 116.5, 22])
    V, M, v = c.esfuerzos(0, np.array([3, 3.075]))
    assert M == ap([31.5, 31.55625]) and v[0] == ap(-4.125e-3) and V[1] == ap(0, abs=1e-9)
    assert c.esfuerzos(1, 1.5)[1] == ap(33)
    crudo = [rigidez_viga(18e3, c.L[e]) @ c.u[c.destinos[e]] for e in (0, 1)]
    assert [-crudo[0][1], crudo[0][3], -crudo[1][1]] == ap([-3, 6, -24])
    assert 36e3 - 12e3**2/24e3 == 30e3


def test_exactitud_nodal():
    """Mismos nudos con una malla cualquiera, y llegada correcta al otro extremo."""
    q = lambda a, b: ("q", -5 - 4*a, -5 - 4*b)
    def malla(x):
        x = np.array(x, float); n = len(x)
        i = int(np.argmin(abs(x - 4))) + 1
        return Viga(x, [2e4]*(n - 1), {(1, 0): 0, (i, 0): -.003, (n, 1): 0, (n, 0): 0},
                    [[q(a, b), ("k", -1e-4)] for a, b in zip(x, x[1:])])
    g, f = malla([0, 4, 9]), malla([0, 1.3, 4, 5, 7.7, 9])
    assert g.u[[1, 3]] == ap(f.u[[1, 5]]) and g.esfuerzos(0, 1.3)[2] == ap(f.u[2])
    for c in (g, f, conductor()):
        for e in range(len(c.L)):
            assert c.esfuerzos(e, c.L[e])[2] == ap(c.u[c.destinos[e][2]], abs=1e-12)


def test_atenuacion():
    t = [0]
    for _ in range(3):
        t.append(1/(4 - t[-1]))
    assert t[1:] == ap([1/4, 4/15, 15/56]) and 1/(4 - .5) == ap(2/7)
    n = 12
    for ult in ({}, {(n + 1, 1): 0}):
        V = Viga(np.arange(n + 1.), [1.]*n, {(k + 1, 0): 0 for k in range(n + 1)} | ult, nodales={(1, 1): -1.})
        M = np.array([V.extremos(e)[3] for e in range(n)])
        assert -M[1]/M[0] == ap(2 - 3**.5, abs=1e-6)
        assert np.all(M[:-2]*M[1:-1] < 0)
