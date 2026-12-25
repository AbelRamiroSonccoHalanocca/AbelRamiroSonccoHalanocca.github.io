"""Verificación independiente de los resultados de hitos/00-prueba.qmd."""
import numpy as np
import pytest
import sympy as sp
import viga_simple as vs

L, w, EI = 6.0, 20e3, 25e9*0.30*0.50**3/12


def test_demostracion_simbolica():
    x = sp.symbols("x")
    l, q, k = sp.symbols("L w EI", positive=True)
    v = sp.Function("v")
    s = sp.dsolve(k*v(x).diff(x, 4) + q, v(x), ics={
        v(0): 0, v(l): 0, v(x).diff(x, 2).subs(x, 0): 0, v(x).diff(x, 2).subs(x, l): 0}).rhs
    assert sp.simplify(s - vs.flecha(x, l, q, k)) == 0
    assert sp.simplify(k*s.diff(x, 2) - vs.momento(x, l, q)) == 0
    assert sp.simplify(-s.subs(x, l/2) - 5*q*l**4/(384*k)) == 0


def test_rigidez_dos_elementos():
    """Camino distinto: ensamblaje de dos elementos de viga con cargas equivalentes."""
    a = L/2
    ke = EI/a**3*np.array([[12, 6*a, -12, 6*a], [6*a, 4*a*a, -6*a, 2*a*a],
                           [-12, -6*a, 12, -6*a], [6*a, 2*a*a, -6*a, 4*a*a]])
    feq = -w*np.array([a/2, a*a/12, a/2, -a*a/12])
    K, f = np.zeros((6, 6)), np.zeros(6)
    for g in ([0, 1, 2, 3], [2, 3, 4, 5]):
        K[np.ix_(g, g)] += ke
        f[g] += feq
    libres = [1, 2, 3, 5]
    u = np.zeros(6)
    u[libres] = np.linalg.solve(K[np.ix_(libres, libres)], f[libres])
    assert u[2] == pytest.approx(vs.flecha(a, L, w, EI), rel=1e-10)
    extremo = ke @ u[:4] - feq                      # fuerzas en los extremos
    assert extremo[3] == pytest.approx(vs.momento(a, L, w), rel=1e-10)
    assert extremo[0] == pytest.approx(w*L/2)       # reacción por equilibrio


def test_valores_impresos():
    assert 25e9*0.30*0.50**3/12 == pytest.approx(78125e3)
    assert round(vs.momento(L/2, L, w)/1e3, 1) == 90.0
    d = -vs.flecha(L/2, L, w, EI)
    assert round(d*1e3, 2) == 4.32
    assert round(L/d) == 1389
