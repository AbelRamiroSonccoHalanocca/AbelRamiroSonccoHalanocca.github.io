"""Capítulo 5: valores impresos en los ejemplos y ejercicios."""
from itertools import product
import numpy as np
import pytest
from scipy.integrate import quad
from viga import Viga, rigidez_viga
from test_05_teoria import APC, conductor

ap = pytest.approx
q = lambda w: ("q", -w, -w)


def ext(V, e):
    """Máximo, posición y mínimo del momento; descenso máximo (mm)."""
    s = np.linspace(0, V.L[e], 20001)
    _, M, v = V.esfuerzos(e, s)
    return M.max(), s[M.argmax()], M.min(), -1e3*v.min()


def test_basicos():
    P = Viga([0, 4], [2e4], {(1, 0): 0, (1, 1): 0, (2, 0): 0}, [[q(30)]])
    assert P.u[3] == ap(2e-3) and P.extremos(0) == ap([75, 60, 45, 0], abs=1e-9)
    assert P.esfuerzos(0, 2)[2] == ap(-2e-3) and ext(P, 0)[0] == ap(33.75)
    vol = lambda **k: Viga([0, 3], [18e3], {(1, 0): 0, (1, 1): 0}, **k)
    assert vol(nodales={(2, 0): -20}).u[2:] == ap([-.01, -.005])
    b = vol(cargas=[[q(16)]])
    assert b.u[2:] == ap([-.009, -.004]) and b.extremos(0)[1] == ap(72)
    assert vol(nodales={(2, 0): -24}).u[2] == ap(-.012)
    assert vol(nodales={(2, 1): 30}).u[2:] == ap([7.5e-3, 5e-3])


def test_asiento():
    a, t = conductor({**APC, (2, 0): -.01}, None), conductor({**APC, (2, 0): -.01})
    assert a.u[[3, 5]] == ap([1e-3, 4.5e-3]) and a.extremos(0) == ap([13, 36, -13, 42])
    assert list(a.reacciones.values()) == ap([13, 36, -27, 14])
    assert list(t.reacciones.values()) == ap([74.5, 99, 89.5, 36]) and ext(t, 0)[0] == ap(39.8, abs=.05)


def muro(p, cargas_top=0, k=None):
    EI = 25e6*.25**3/12
    base = {(1, 1): 0} if k is None else {}
    return Viga([0, 4], [EI], {(1, 0): 0, (2, 0): 0} | base, [[("q", -p - cargas_top, -cargas_top)]],
                resortes={(1, 1): k} if k else {})


def test_muro():
    a = muro(36)
    assert a.extremos(0) == ap([57.6, 38.4, 14.4, 0], abs=1e-9) and a.u[3] == ap(.59e-3, abs=1e-5)
    M, x = ext(a, 0)[:2]
    assert M == ap(17.2, abs=.05) and 4 - x == ap(1.789, abs=1e-3)
    for k, b, t, r in ((None, 48.4, 22.6, 21.9), (5e4, 32.5, 29.8, 25.9), (1e-6, 0, 46.8, 34)):
        c = muro(36, 5, k)
        assert (c.extremos(0)[1], ext(c, 0)[0], c.extremos(0)[2]) == ap((b, t, r), abs=.06)
    assert muro(36, 5, 5e4).u[[1, 3]] == ap([-.650e-3, 1.120e-3], abs=6e-7)


def test_gerber():
    l, c = 8., 8*(3 - 8**.5)
    G = Viga([0, l, l + c, 2*l], [4e4]*3, {(1, 0): 0, (2, 0): 0, (4, 0): 0}, [[q(25)]]*3, rotulas=(3,))
    assert G.destinos[2] == [4, 8, 6, 7] and len(G.l) == 6
    assert [ext(G, 0)[0], -ext(G, 1)[2], ext(G, 2)[0]] == ap([137.258]*3, abs=1e-3)
    assert G.extremos(1)[3] == ap(0, abs=1e-8) and G.u[4] == ap(3.68e-3, abs=5e-6)
    assert G.u[[1, 3, 5, 8]] == ap([-8.76e-3, 4.18e-3, 1.96e-3, -8.14e-3], abs=6e-6)
    c = (1 - .5**.5)/2
    T = Viga([0, 1, 1 + c, 2 - c, 2, 3], [1.]*5, {(k, 0): 0 for k in (1, 2, 5, 6)}, [[q(1)]]*5, rotulas=(3, 4))
    assert c == ap(.1464, abs=5e-5)
    assert [-ext(T, 0)[2], ext(T, 2)[0], ext(T, 0)[0]] == ap([1/16, 1/16, .0957], abs=3e-5)


def test_termico():
    T = Viga([0, 15, 30], [1.2e6]*2, {(1, 0): 0, (2, 0): 0, (3, 0): 0}, [[("k", -1e-4)]]*2)
    assert T.u[1] == ap(.375e-3) and T.extremos(0)[3] == ap(180)
    assert list(T.reacciones.values()) == ap([12, -24, 12])
    c = conductor(cargas=[[("k", -5e-4)]]*2)
    assert c.u[[3, 5]] == ap([.15e-3, -.45e-3]) and c.extremos(0)[[1, 3]] == ap([-8.1, 10.8])
    assert [c.reacciones[k] for k in ((1, 0), (2, 0), (3, 0))] == ap([.45, -4.05, 3.6])


@pytest.mark.parametrize("m,t1,M1,M2", [(1, -1.5, 9, -3), (2, 0, -45, -48), (4, .375, -58.5, -59.25), (8, .46875, -61.875, -62.0625)])
def test_malla(m, t1, M1, M2):
    x, n, h = [*np.linspace(0, 6, m + 1), 9], m + 1, 6/m
    a = {(1, 0): 0, (1, 1): 0, (n, 0): 0, (n + 1, 0): 0}
    maq = [[("P", -80, 1.5)]]
    c = Viga(x, [18e3]*n, a, [[q(20)]]*m + maq)
    s = Viga(x, [18e3]*n, a, [[]]*m + maq, {(k + 1, 0): -20*h*(.5 if k in (0, m) else 1) for k in range(n)})
    assert c.u[2*m + 1] == ap(.5e-3) and -c.extremos(0)[1] == ap(-63)
    assert -(rigidez_viga(18e3, h) @ c.u[c.destinos[0]])[1] == ap(M2)
    assert 1e3*s.u[2*m + 1] == ap(t1, abs=1e-9) and -s.extremos(0)[1] == ap(M1)


def test_tubo():
    I = np.pi*.4**3*.01/8
    EI = 2e8*I
    c = 6*EI*.02/100
    assert (I, EI, c) == ap((2.513e-4, 50265, 60.3), rel=1e-3)
    for n, M in ((1, 30.2), (2, 43.1), (3, 44.1), (4, 44.2)):
        V = Viga(np.arange(2*n + 1)*10., [EI]*2*n, {(k + 1, 0): -.02*(k == n) for k in range(2*n + 1)})
        assert V.extremos(n - 1)[3] == ap(M, abs=.06)
    V = Viga(np.arange(21)*10., [EI]*20, {(k + 1, 0): -.02*(k == 10) for k in range(21)})
    assert [V.extremos(9 + j)[3] for j in range(5)] == ap([(3**.5 - 1)*c, -28., 7.5, -2., .5], abs=.06)
    assert V.extremos(9)[3]*.205/I/1e3 == ap(36, abs=.1)


AP3 = {(k, 0): 0 for k in (1, 2, 3, 4)}
V3 = lambda w, ap3=AP3: Viga([0, 6, 14, 20], [60e3]*3, ap3, [[q(a)] for a in w])


def test_integrador():
    MB = lambda V: (V.extremos(0)[3], V.extremos(1)[3])
    assert MB(V3((1, 0, 0))) == ap((-2.1, .6)) and MB(V3((0, 1, 0))) == ap((-32/9, -32/9))
    casos = {t: V3([12 + 12*k for k in t]) for t in product((0, 1), repeat=3)}
    E = {t: [ext(V, e) for e in range(3)] for t, V in casos.items()}
    mejor = lambda f: max(casos, key=f)
    assert min(MB(V)[0] for V in casos.values()) == ap(-128.53, abs=.01) == MB(casos[1, 1, 0])[0]
    assert mejor(lambda t: E[t][0][0]) == (1, 0, 1) and E[1, 0, 1][0][:2] == ap((72.25, 2.454), abs=.01)
    assert mejor(lambda t: E[t][1][0]) == (0, 1, 0) and E[0, 1, 0][1][0] == ap(88.67, abs=.01)
    assert min(V.esfuerzos(1, 4)[1] for V in casos.values()) == ap(17.33, abs=.01)
    assert (E[1, 1, 1][0][0], E[1, 1, 1][1][0], MB(casos[1, 1, 1])[0]) == ap((55.85, 70.67, -121.33), abs=.01)
    assert (E[0, 1, 0][1][3], E[1, 1, 1][1][3]) == ap((7.556, 5.156), abs=1e-3)
    R = lambda n: sorted(V.reacciones[n, 0] for V in casos.values())
    assert (R(2)[-1], R(1)[-1], R(1)[0]) == ap((193.47, 58.89, 18.78), abs=.01)
    todo = casos[1, 1, 1].reacciones
    assert (todo[2, 0], todo[1, 0]) == ap((188.2, 51.8), abs=.05)


def test_integrador_asiento():
    A = AP3 | {(3, 0): -.01}
    V = V3((0, 0, 0), A)
    assert 1e3*V.u[1::2] == ap([.4861, -.9722, .1389, 2.4306], abs=1e-4)
    assert (V.extremos(0)[3], V.extremos(1)[3]) == ap((-29.17, 45.83), abs=.01)
    c = {t: V3([12 + 12*k for k in t], A) for t in product((0, 1), repeat=3)}
    assert min(V.extremos(0)[3] for V in c.values()) == ap(-157.7) and min(V.extremos(1)[3] for V in c.values()) == ap(-82.7)
    assert max(ext(V, 1)[0] for V in c.values()) == ap(98.83, abs=.01) and max(ext(V, 2)[0] for V in c.values()) == ap(92.21, abs=.01)


def test_ejercicios():
    assert rigidez_viga(2e4, 4) @ [0, 1e-3, -2e-3, 0] == ap([15, 35, -15, 25])
    c = conductor(cargas=[[q(20)], [("P", -40, 1.5)]])
    assert c.u[[3, 5]] == ap([1.25e-3, 0], abs=1e-12) and c.extremos(0)[[1, 3]] == ap([67.5, -45])
    assert [c.reacciones[k] for k in ((1, 0), (2, 0), (3, 0))] == ap([63.75, 91.25, 5])
    F = {(1, 0): 0, (1, 1): 0, (3, 0): 0, (3, 1): 0}
    d = Viga([0, 2, 6], [1.]*2, F, nodales={(2, 0): -90})
    assert d.u[2:4] == ap([-71.11, -26.67], abs=.005) and (d.extremos(0)[1], d.extremos(1)[3]) == ap((80, -40))
    h = Viga([0, 1, 2], [1.]*2, F, [[q(1)], []])               # media carga, L = 2
    assert [h.reacciones[k] for k in F] == ap([13/16, 11/48, 3/16, -5/48])
    x = 3*(1 - 3**-.5)
    assert conductor().esfuerzos(0, x)[1] == ap(-3 + 1.5*x)
    s = np.linspace(0, 1, 30001); N2 = s*(1 - s)**2
    assert (N2.max(), s[N2.argmax()]) == ap((4/27, 1/3), abs=1e-4)


def test_cartela():
    L, P, E0 = 3., 20., 18e3
    ex = quad(lambda s: P*s*s/(E0*(1 + s/L)**3), 0, L)[0]
    assert ex == ap(P*L**3/E0*(np.log(2) - 5/8)) == ap(2.0444e-3, abs=1e-7)
    for n, d, e in ((1, 2.963, 44.9), (2, 2.273, 11.2), (4, 2.099, 2.69), (8, 2.058, .66), (16, 2.048, .16)):
        x = np.linspace(0, L, n + 1)
        V = Viga(x, list(E0*(2 - (x[1:] + x[:-1])/2/L)**3), {(1, 0): 0, (1, 1): 0}, nodales={(n + 1, 0): -P})
        assert (-1e3*V.u[2*n], 100*(-V.u[2*n]/ex - 1)) == ap((d, e), abs=.05)
