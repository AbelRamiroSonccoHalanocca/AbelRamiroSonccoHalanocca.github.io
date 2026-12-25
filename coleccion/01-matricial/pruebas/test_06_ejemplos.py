"""Capítulo 6: valores impresos en los ejemplos y ejercicios."""
import numpy as np
import pytest
from edificios import marco
from portico import Portico, rigidez_local, transformacion
from test_06_teoria import BR, H, W, XY, caso, fijos

ap = pytest.approx


def test_barra():
    T, _ = transformacion((0, 0), (3, 4)); k = T.T @ rigidez_local(1.2e6, 24e3, 5) @ T
    assert k[0] == ap([87874.6, 114094.1, -4608, -87874.6, -114094.1, -4608], abs=.06)
    assert k[1, 1] == ap(154429.4, abs=.05) and k[2] == ap([-4608, 3456, 19200, 4608, -3456, 9600])
    u = np.array([0, 0, 0, 1e-3, -.5e-3, 1e-3]); f = T @ k @ u
    assert f == ap([-48, 8.294, 15.936, 48, -8.294, 25.536], abs=.001)
    assert (k @ u)[3:5] == ap([35.44, 33.42], abs=.01)


def test_ele():
    d = dict(EA=1.2e6, EI=24e3, apoyos=fijos(1, 3), cargas={2: [("h", 42)]})
    p = Portico([(0, 0), (0, 3), (4, 3)], [(1, 2), (2, 3)], **d, inextensible=True)
    assert p.u[5] == ap(-1e-3) and p.extremos(1) == ap([75, -16, -16, -75, 16, -32])
    assert p.extremos(2) == ap([16, 75, 32, -16, 93, -68])
    p = Portico([(0, 0), (0, 3), (4, 3)], [(1, 2), (2, 3)], **d)
    assert 1e3*p.u[4:6] == ap([-.186, -.985], abs=.001) and p.extremos(1)[[0, 5]] == ap([74.3, -30.7], abs=.05)


def test_rampa():
    for d, N in ((1, [-14.4, 0, 14.4]), (0, [-54.4, -40, -25.6])):
        p = Portico([(0, 0), (4, 3)], [(1, 2)], 1.2e6, 24e3, {(1, 0): 0, (1, 1): 0, (2, d): 0}, {1: [("h", 12)]})
        n, V, M, _ = p.esfuerzos(1, [0, 2.5, 5])
        assert n == ap(N, abs=1e-9) and V == ap([19.2, 0, -19.2], abs=1e-9) and M == ap([0, 24, 0], abs=1e-9)


def test_bases_articuladas():
    p = caso(W, bases=2, inextensible=True)
    assert p.u[5] == ap(-3.692e-3, abs=1e-6) and p.extremos(1)[[1, 5]] == ap([-16.6, -66.5], abs=.05)
    p = caso(nodales=H, bases=2, inextensible=True)
    assert p.u[[3, 5]] == ap([.035, -.00375]) and p.extremos(1)[[0, 5]] == ap([-30, 90])
    p = caso(W, H, bases=2, inextensible=True); s = np.linspace(0, 6, 6001)
    assert p.esfuerzos(2, s)[2].max() == ap(91.6, abs=.05)
    assert [p.reacciones[k] for k in ((1, 0), (1, 1), (4, 0), (4, 1))] == ap([-5.9, 66, -39.1, 126], abs=.02)


def test_dilatacion():
    t = {2: [("e", 3.6e-4)]}
    p = caso(t, inextensible=True)
    assert p.extremos(1)[[2, 5]] == ap([-6.075, -2.43]) and p.u[3] == ap(-1.08e-3)
    assert caso(t).extremos(1)[[1, 2]] == ap([-2.12, -6.05], abs=.006)
    todas = caso({e: [("e", 3.6e-4)] for e in (1, 2, 3)}, inextensible=True)
    assert todas.extremos(1)[[2, 5]] == ap([-6.075, -2.43])
    n = 10; xy = [(6*i, y) for i in range(n + 1) for y in (0, 4)]
    br = [(2*i + 1, 2*i + 2) for i in range(n + 1)] + [(2*i + 2, 2*i + 4) for i in range(n)]
    p = Portico(xy, br, 1.2e6, 24e3, fijos(*range(1, 2*n + 2, 2)), {e: [("e", 3.6e-4)] for e in range(n + 2, 2*n + 2)})
    assert 1e3*p.u[3] == ap(-9.27, abs=.005) and p.extremos(1)[2] == ap(-60.2, abs=.05)
    assert max(p.extremos(e)[0] for e in range(n + 2, 2*n + 2)) == ap(85.2, abs=.05)


def test_columna_corta():
    p = Portico([(0, 0), (0, 4), (6, 4), (6, 2)], BR, 1.2e6, 24e3, fijos(1, 4), nodales={(2, 0): 57}, inextensible=True)
    assert 1e3*p.u[[3, 5, 8]] == ap([2.889, -.333, -1.583], abs=.001)
    assert p.extremos(1)[[1, 2, 5]] == ap([10, 22, 18]) and p.extremos(3)[[1, 2, 5]] == ap([47, 66, 28])


def nave(tirante=False, **k):
    b, EA, EI = [(1, 2), (2, 3), (3, 4), (5, 4)], [1.2e6]*4, [24e3, 39e3, 39e3, 24e3]
    if tirante:
        b, EA, EI = b + [(2, 4)], EA + [1e5], EI + [1e-6]
    return Portico([(0, 0), (0, 4), (6, 6.5), (12, 4), (12, 0)], b, EA, EI, fijos(1, 5),
                   {2: [("h", 10)], 3: [("h", 10)]}, **k)


def test_dos_aguas():
    p, s = nave(inextensible=True), np.linspace(0, 6.5, 6501)
    assert 1e3*p.u[[3, 5, 7]] == ap([-4.89, -1.175, -11.74], abs=.005)
    assert p.extremos(1)[[2, 5]] == ap([-58.1, -72.2], abs=.05) and p.extremos(2)[5] == ap(26.3, abs=.05)
    assert p.reacciones[1, 0] == ap(32.58, abs=.01) and p.esfuerzos(2, s)[2].max() == ap(35.5, abs=.05)
    p = nave(); assert 1e3*p.u[[3, 7]] == ap([-4.76, -12.2], abs=.005) and p.reacciones[1, 0] == ap(32.4, abs=.05)
    assert p.extremos(1)[[2, 5]] == ap([-57.5, -72.2], abs=.06) and p.extremos(2)[5] == ap(26.8, abs=.05)
    p = nave(True)
    assert p.extremos(5)[3] == ap(37.5, abs=.05) and 1e3*p.u[7] == ap(-6.5, abs=.01)
    assert p.reacciones[1, 0] == ap(18.9, abs=.05) and p.extremos(1)[[2, 5]] == ap([-31.9, -43.6], abs=.06)
    assert p.extremos(2)[5] == ap(-4.7, abs=.05) and p.esfuerzos(2, s)[2].max() == ap(22.9, abs=.06)
    r = Portico([(0, 0), (0, 4), (12, 4), (12, 0)], BR, 1.2e6, [24e3, 39e3, 24e3], fijos(1, 4), {2: [("h", 10)]}, inextensible=True)
    assert r.extremos(1)[5] == ap(-94.4, abs=.05) and r.esfuerzos(2, 6.)[2] == ap(85.6, abs=.05)


@pytest.mark.parametrize("n,ine,com,est", [(3, 3.41, 3.46, .06), (5, 9.69, 10.05, .37), (10, 39.18, 44.41, 5.33),
                                           (15, 88.34, 113.96, 25.88), (20, 157.2, 236.7, 80.1), (30, 353.9, 749.1, 396.7)])
def test_esbelto(n, ine, com, est):
    d = ((3,)*n, (6,), 4e6, 25e6*.4**4/12, 3.75e6, 78125, 0, (10,)*n)
    assert [1e3*marco(*d, inextensible=k).u[6*n] for k in (True, False)] == ap([ine, com], abs=.051 if n > 15 else .0051)
    j = np.arange(1, n + 1)
    assert 1e3*10*27*(j**2*(3*n - j)).sum()/6/7.2e7 == ap(est, abs=.051 if n > 15 else .0051)


D = dict(alturas=(3.5, 3, 3), luces=(6, 4), EAc=4e6, EIc=25e6*.4**4/12, EAv=3.75e6, EIv=78125)


def test_integrador():
    G, S = marco(**D, w=30), marco(**D, F=(40, 60, 80))
    assert 1e3*S.u[[9, 18, 27]] == ap([6.28, 11.58, 14.77], abs=.005)
    k = np.array([36*D["EIc"]/h**3 for h in D["alturas"]])
    assert np.cumsum(np.array([180, 140, 80])/k)*1e3 == ap([4.02, 5.99, 7.11], abs=.005)
    assert 1e3*marco(**D, F=(40, 60, 80), inextensible=True).u[27] == ap(14.46, abs=.005)
    for piso, Vh in enumerate((630, 420, 240)):
        assert sum(S.extremos(3*piso + c)[[2, 5]].sum() for c in (1, 2, 3)) == ap(Vh)
    M = lambda p, e, i: (-1 if i == 1 else 1)*p.extremos(e)[2 if i == 1 else 5]
    tabla = {(10, 1): (-71.3, 105.6), (10, 2): (-90.5, -87.8), (11, 1): (-52.8, 118.0), (11, 2): (-29.5, -136.1)}
    for (e, i), v in tabla.items():
        assert (M(G, e, i), M(S, e, i)) == ap(v, abs=.06)
    s, mas, menos = np.linspace(0, 6, 6001), marco(**D, w=30, F=(40, 60, 80)), marco(**D, w=30, F=(-40, -60, -80))
    assert [p.esfuerzos(10, s)[2].max() for p in (G, mas, menos)] == ap([54.3, 84.0, 59.2], abs=.06)
    assert (M(mas, 10, 1), M(menos, 10, 1), M(mas, 10, 2), M(menos, 10, 2)) == ap((34.3, -176.9, -178.2, -2.7), abs=.06)
    assert (M(mas, 11, 1), M(menos, 11, 1), M(mas, 11, 2), M(menos, 11, 2)) == ap((65.2, -170.8, -165.6, 106.5), abs=.06)
    for c, (N, m) in {1: ((-260.5, 66.7, -193.9, -327.2), (-13.2, 115.9, 102.7, -129.1)),
                      2: ((-474.4, 62.5, -411.9, -536.8), (8.7, 136.0, 144.7, -127.3)),
                      3: ((-165.1, -129.1, -294.3, -36.0), (7.1, 121.5, 128.6, -114.4))}.items():
        assert [-p.extremos(c)[0] for p in (G, S, mas, menos)] == ap(N, abs=.06)
        assert [p.extremos(c)[2] for p in (G, S, mas, menos)] == ap(m, abs=.06)


def test_integrador_articulado():
    S = marco(**D, F=(40, 60, 80), bases="articuladas")
    P = marco(**D, w=30, F=(40, 60, 80), bases="articuladas")
    assert 1e3*S.u[[9, 27]] == ap([23.9, 34.2], abs=.05)
    assert [S.extremos(c)[5] for c in (1, 2, 3)] == ap([182.7, 244.8, 202.5], abs=.06)
    assert [P.extremos(2)[5], P.extremos(10)[5], P.extremos(11)[5]] == ap([257.8, -241.8, -266.4], abs=.06)
    assert marco(**D, w=30, F=(40, 60, 80)).extremos(2)[5] == ap(123.4, abs=.05)


def test_ejercicios():
    p = Portico(XY, BR, 1.2e6, 24e3, fijos(1, 4), {2: [("h", 16)]}, {(2, 0): 90}, inextensible=True)
    assert 1e3*p.u[[3, 5, 8]] == ap([16, -4.5, -1.5])
    assert p.extremos(1)[[1, 2, 5]] == ap([31.5, 90, 36]) and p.extremos(3)[[1, 2, 5]] == ap([58.5, 126, 108])
    T, L = transformacion((0, 0), (6, 6/3**.5)); w = 3*L/6 + 5
    assert w == ap(8.464, abs=.001) and w*3 == ap(25.4, abs=.05) and w*T[0, 0]*T[0, 1]*L/2 == ap(12.7, abs=.01)
    p = Portico(XY, BR + [(1, 3)], [1.2e6]*3 + [1e5], [24e3]*3 + [1e-6], fijos(1, 4), nodales={(2, 0): 45})
    assert 1e3*p.u[[3, 6]] == ap([3.15, 2.96], abs=.006) and p.extremos(4)[3] == ap(33.6, abs=.01)
    assert [p.extremos(1)[2], p.extremos(3)[2]] == ap([21.0, 20.0], abs=.05)
    kd = 1e5/52**.5*36/52; u = 45/(5625 + kd)
    assert (1e3*u, kd*u, kd*u/(36/52)**.5, 54*u/.008) == ap((2.96, 28.4, 34.1, 19.95), abs=.03)
    p = Portico(XY, BR, 1.2e6, 24e3, {**fijos(1, 4), (4, 1): -.01}, inextensible=True)
    assert 1e3*p.u[[3, 5, 8]] == ap([2.667, -1.333, -1.333], abs=.001) and p.extremos(1)[[2, 5]] == ap([8, -8])
