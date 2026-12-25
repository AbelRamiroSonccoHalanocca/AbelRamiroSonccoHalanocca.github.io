"""Capítulo 6: teoremas y programas."""
import numpy as np
import pytest
from portico import Portico, equivalentes, rigidez_local, transformacion
from viga import Viga

ap = pytest.approx
XY, BR = [(0, 0), (0, 4), (6, 4), (6, 0)], [(1, 2), (2, 3), (4, 3)]
W, H = {2: [("h", 32)]}, {(2, 0): 45}


def fijos(*n, g=3):
    return {(a, d): 0 for a in n for d in range(g)}


def caso(cargas={}, nodales={}, bases=3, EA=1.2e6, EI=24e3, **k):
    return Portico(XY, BR, EA, EI, fijos(1, 4, g=bases), cargas, nodales, **k)


def test_bloques_y_rango():
    k = rigidez_local(2e5, 3e4, 5)
    assert np.linalg.matrix_rank(k) == 3 and np.linalg.eigvalsh(k).min() > -1e-6
    T, L = transformacion((1, 2), (4, 6))
    assert T @ T.T == ap(np.eye(6)) and L == 5
    a, i, B = 2e5/5, 3e4/5, np.array([[-1, 0, 0, 1, 0, 0], [0, .2, 1, 0, -.2, 0], [0, .2, 0, 0, -.2, 1]])
    assert B.T @ np.array([[a, 0, 0], [0, 4*i, 2*i], [0, 2*i, 4*i]]) @ B == ap(k)


def test_matriz_explicita_simbolica():
    import sympy as sp
    a, b, g, i, c, s = sp.symbols("a b g i c s")
    kl = sp.Matrix([[a, 0, 0, -a, 0, 0], [0, b, g, 0, -b, g], [0, g, 4*i, 0, -g, 2*i],
                    [-a, 0, 0, a, 0, 0], [0, -b, -g, 0, b, -g], [0, g, 2*i, 0, -g, 4*i]])
    R = sp.Matrix([[c, s, 0], [-s, c, 0], [0, 0, 1]]); T = sp.diag(R, R)
    x, y, z, G, C = a*c**2 + b*s**2, a*s**2 + b*c**2, (a - b)*c*s, g*s, g*c
    libro = sp.Matrix([[x, z, -G, -x, -z, -G], [z, y, C, -z, -y, C], [-G, C, 4*i, G, -C, 2*i],
                       [-x, -z, G, x, z, G], [-z, -y, -C, z, y, -C], [-G, C, 2*i, G, -C, 4*i]])
    assert (T.T*kl*T - libro).applyfunc(sp.expand) == sp.zeros(6)


def test_movimiento_rigido():
    k, w = rigidez_local(1.2e6, 24e3, 5), 1e-3
    T, _ = transformacion((0, 0), (3, 4))
    assert T.T @ k @ T @ np.array([.2, -.1, w, .2 - 4*w, -.1 + 3*w, w]) == ap(np.zeros(6), abs=1e-7)


def test_viga_horizontal_es_el_capitulo_5():
    cargas = [("q", -10, -30), ("P", -40, 1.7), ("k", -2e-4)]
    a = {(1, 1): 0, (1, 2): 0, (2, 1): 0}
    p = Portico([(0, 0), (5, 0)], [(1, 2)], 1e6, 2e4, {**a, (1, 0): 0}, {1: cargas})
    v = Viga([0, 5], [2e4], {(1, 0): 0, (1, 1): 0, (2, 0): 0}, [cargas])
    s = np.linspace(0, 5, 7)
    assert p.esfuerzos(1, s)[1:] == ap(np.array(v.esfuerzos(0, s)))


def test_caso_conductor():
    p = caso(nodales=H, inextensible=True)
    assert p.u[3:6] == ap([.008, 0, -.0015], abs=1e-12) and p.u[6:9] == ap([.008, 0, -.0015], abs=1e-12)
    assert p.extremos(1) == ap([-12, 22.5, 54, 12, -22.5, 36])
    p = caso(W, inextensible=True)
    assert p.u[5] == ap(-.003) and p.extremos(1) == ap([96, -27, -36, -96, 27, -72])
    p = caso(W, H, inextensible=True)
    assert p.extremos(2) == ap([49.5, 84, 36, -49.5, 108, -108])
    s = np.linspace(0, 6, 6001); M = p.esfuerzos(2, s)[2]
    assert M.max() == ap(74.25) and s[M.argmax()] == ap(2.625) and p.esfuerzos(2, 3.)[2] == ap(72)
    r = caso(W, H)
    assert 1e3*r.u[3:6] == ap([8.14, -.28, -4.55], abs=.006)
    assert np.r_[r.extremos(1), r.extremos(3)][[2, 5, 8, 11]] == ap([18.8, -35.8, 89.4, 107.7], abs=.06)


def test_llegada_al_otro_extremo():
    """Las fuerzas integradas desde el nudo 1 deben reproducir el nudo 2."""
    p = Portico([(0, 0), (1, 3), (5, 5), (8, 0)], [(1, 2), (2, 3), (4, 3)], 1e6, [2e4, 3e4, 1e4], fijos(1, 4),
                {1: [("g", 4, -3)], 2: [("h", 12), ("P", -20, 1.3)], 3: [("k", 1e-4), ("e", 2e-4)]}, {(3, 0): 15})
    for e in (1, 2, 3):
        L, f = p.L[e - 1], p.extremos(e); N, V, M, v = p.esfuerzos(e, L)
        assert [N, V, M] == ap([f[3], -f[4], f[5]], abs=1e-8)
        assert v == ap((p.T[e - 1] @ p.u[p.destinos[e - 1]])[4], abs=1e-12)
    R = p.reacciones
    c, s = 4/20**.5, 2/20**.5
    assert R[1, 0] + R[4, 0] == ap(-15 - 4*10**.5 - 20*s)
    assert R[1, 1] + R[4, 1] == ap(3*10**.5 + 48 + 20*c)


def test_proyeccion():
    T, L = transformacion((0, 0), (6, 2.5))
    c, s = T[0, :2]
    f = equivalentes([("q", -10*c*c, -10*c*c), ("p", -10*c*s)], 1e6, 1e4, L)
    assert L == 6.5 and T.T @ f == ap([0, -30, -30, 0, -30, 30], abs=1e-10)


def test_estabilidad():
    libre = Portico(XY, BR, 1e6, 1e4, fijos(1)).K
    assert 12 - np.linalg.matrix_rank(libre, tol=1e-3) == 3
    tri = dict(rotulas=[(2, 2)], bases=2)
    assert np.isfinite(caso(W, **tri).u).all() and caso(W, **tri).extremos(3)[5] == ap(0, abs=1e-8)
    with pytest.raises(ValueError):
        caso(W, rotulas=[(2, 1), (2, 2)], bases=2)


def test_limite_inextensible():
    ex = caso(W, H, inextensible=True)
    er = [abs(caso(W, H, EA=1.2e6*n).u - ex.u).max() for n in (10, 100, 1000)]
    assert er[0]/er[1] == ap(10, rel=.02) and er[1]/er[2] == ap(10, rel=.01)
    assert -caso(W, H, EA=1.2e9).extremos(1)[0] == ap(-84, abs=.01)


@pytest.mark.parametrize("rho", [1e-6, .1, 2/3, 3, 1e4])
def test_viga_columna(rho):
    EI = [1e4, rho*1e4/4*6, 1e4]
    p = caso(nodales={(2, 0): 1}, EI=EI, inextensible=True)
    k = 12*1e4/64
    assert 1/p.u[3] == ap(k*(1 + 6*rho)/(2 + 3*rho), rel=1e-6)
    f = p.extremos(1)
    assert f[2]/(f[2] + f[5]) == ap((1 + 3*rho)/(1 + 6*rho), rel=1e-6)
    if rho > 1e-3:
        assert 1/caso(nodales={(2, 0): 1}, EI=EI, bases=2, inextensible=True).u[3] == ap(k*rho/(1 + 2*rho), rel=1e-6)
        assert (1 + 6*rho)*(1 + 2*rho)/(rho*(2 + 3*rho)) > 4


def test_ecuacion_mecanismo():
    """Válida con cualquier solución en equilibrio, también con deformación axial."""
    p = Portico([(0, 0), (0, 4), (6, 6.5), (12, 4), (12, 0)], [(1, 2), (2, 3), (3, 4), (5, 4)], 1e5,
                2e4, fijos(1, 5), {2: [("h", 10)], 3: [("h", 10)]})
    m = [p.extremos(e)[[2, 5]].sum() for e in (1, 2)]
    assert m[0]/4 - .4*m[1] == ap(-72)


def test_excentricidad():
    e, k = .2, rigidez_local(1e6, 2e4, 5)
    E = np.eye(6); E[0, 2] = E[3, 5] = -e
    r = E.T @ k @ E
    assert r[2, 2] == ap(4*2e4/5 + 1e6/5*e**2) and r[0, 2] == ap(-1e6/5*e)
