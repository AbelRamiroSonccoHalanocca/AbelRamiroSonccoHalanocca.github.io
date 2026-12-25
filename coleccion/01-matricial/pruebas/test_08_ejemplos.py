"""Capítulo 8: valores impresos en los ejemplos y ejercicios."""
import numpy as np
import pytest
from elementos import Barra, Marco, condensar, flexibilidad, rigidez, timoshenko, winkler
from muro_acoplado import continuo, muro_acoplado
from viga import Viga, equivalentes, rigidez_viga

ap, inf = pytest.approx, np.inf
fijos = lambda *n: {(a, d): 0 for a in n for d in range(3)}


@pytest.mark.parametrize("barra, largo, V, M", [(Barra(1, 112500), 4.8, 5.86, 14.06), (Barra(1, 112500), 1.2, 93.75, 56.25),
    (Barra(1, 112500, c=(1.8, 1.8)), 4.8, 375, 900), (Barra(1, 112500, 1.25e6, c=(1.8, 1.8)), 4.8, 214.3, 514.3),
    (Barra(1, 112500, 1.25e6, giro=(562500, 562500), c=(1.8, 1.8)), 4.8, 136.4, 327.3)])
def test_dintel(barra, largo, V, M):
    assert (barra.formar(largo)[0] @ [0, 0, 1e-4, 0, 0, 1e-4])[1:3] == ap([V, M], abs=.05)


@pytest.mark.parametrize("GA, fila", [(inf, (337.5, 337.5, 189.8, 1080)), (3e6, (301.3, 349.6, 203.6, 964.3))])
def test_transferencia(GA, fila):
    def m(q, B):
        b = lambda: Barra(1e7, 1.08e6, GA, q=q)
        return Marco([(0, 0), (3, 0), (6, 0)], [(1, 2, b()), (2, 3, b())], {(1, 0): 0, (1, 1): 0, (2, 1): B, (3, 1): 0})
    p = m(-300, 0); R = p.reacciones[1, 1]
    assert (-p.caras(1)[3], R, R*R/600, m(0, -.003).caras(1)[3]) == ap(fila, abs=.05)


def test_rotula():
    K, f = condensar(rigidez_viga(24e3, 6), equivalentes([("q", -32, -32)], 24e3, 6), [3])
    assert K == ap(np.array([[333.33, 2000, -333.33], [2000, 12000, -2000], [-333.33, -2000, 333.33]]), abs=.01)
    assert f == ap([-120, -144, -72])


@pytest.mark.parametrize("k, viga, H, w", [(1e-3, 0, (20, 90, 0), 0), (8e3, 48, (12.5, 67.5, 22.5), 41.1),
    (24e3, 72, (10, 60, 30), 57.6), (72e3, 86.4, (8.75, 56.2, 33.8), 66.5), (inf, 96, (8, 54, 36), 72)])
def test_uniones(k, viga, H, w):
    c = lambda **o: Barra(1e10, 24e3, **o)
    p = lambda q, F: Marco([(0, 0), (0, 4), (6, 4), (6, 0)], [(1, 2, c()), (2, 3, c(giro=(k, k), q=-q)), (4, 3, c())],
                           fijos(1, 4), {(2, 0): F})
    assert -c(giro=(k, k), q=-32).formar(6)[1][2] == ap(viga, abs=.01)
    a = p(0, 45); assert (1e3*a.u[1, 0], *a.nudos(1)[[2, 5]]) == ap(H, abs=.06)
    assert p(32, 0).nudos(2)[2] == ap(w, abs=.05)


def test_muroviga():
    K = Barra(1, 9e4, c=(1.5, 0)).formar(6.)[0]; f = K @ [0, 0, 2e-3, 0, 0, 0]; g = rigidez_viga(9e4, 6)[:, 1]*2e-3
    assert f[[1, 2, 5]] == ap([88.9, 373.3, 160], abs=.05) and f[2] - 1.5*f[1] == ap(240)
    assert g[[0, 1, 3]] == ap([30, 120, 60]) and g[1] - 1.5*g[0] == ap(75)


def test_cartela():
    f = lambda x: 25e6*.4*(1 - x/2)**3/12
    N = lambda n: (np.linalg.inv(flexibilidad(f, 6, n=n))*6/833333.333)[[0, 0, 1], [0, 1, 1]]
    for n, v in ((2, (2.729, .938, 1.021)), (3, (2.452, .730, .868)), (4, (2.433, .716, .858)), (12, (2.431, .716, .858))):
        assert N(n) == ap(v, abs=6e-4)
    l = np.log(2); F = 6/833333.333*np.array([[8*l - 5, 8*l - 6], [8*l - 6, 8*l - 4]])
    assert flexibilidad(f, 6, n=14) == ap(F, rel=1e-6)
    K, q = Barra(1, f, q=-30, n=10).formar(6.)
    assert 1e3*np.linalg.solve(K[4:, 4:], q[4:] + [-50, 0])[0] == ap(-15.57, abs=.005)
    t, p = np.polynomial.legendre.leggauss(6); x = (1 + t)/2
    B = np.array([(12*x - 6)/36, (6*x - 4)/6, (6 - 12*x)/36, (6*x - 2)/6]); kh = (B*p*3*f(x)) @ B.T
    assert kh[[1, 1, 3], [1, 3, 3]]*6/833333.333 == ap([2.85, 1.05, 1.125])
    assert 1e3*np.linalg.solve(kh[2:, 2:], [-140, 90])[0] == ap(-15.39, abs=.005)


def zapata(EI=9e5, L=8.):
    b = lambda: Barra(1e9, EI, kw=4e4)
    return Marco([(0, 0), (1, 0), (7, 0), (L, 0)], [(1, 2, b()), (2, 3, b()), (3, 4, b())], {(1, 0): 0}, {(2, 1): -900, (3, 1): -1500})


def malla(n, L, EI=9e5):
    x = np.linspace(0, L, n + 1); h = L/n; j = lambda a: int(round(a/h)) + 1
    v = Viga(x, [EI]*n, {}, nodales={(j(1), 0): -900, (j(7), 0): -1500},
             resortes={(i + 1, 0): 4e4*h*(.5 if i in (0, n) else 1) for i in range(n + 1)})
    M = np.array([-v.extremos(0)[1]] + [v.extremos(e)[3] for e in range(n)])
    return -20e3*v.u[::2][:n + 1], M, j


def test_zapata():
    m = zapata()
    assert 1e3*m.u[1:3, 1:].ravel() == ap([-5.82, .750, -12.17, -2.864], abs=.005)
    assert -20e3*m.u[[0, 3], 1] == ap([130.6, 299.1], abs=.05) and (m.caras(1)[3], -m.caras(3)[1]) == ap((125.9, 280.7), abs=.05)
    p, M, j = malla(320, 8.)
    assert (p[0], p.min(), p[-1], M[j(1) - 1], M.min(), M[j(7) - 1]) == ap((130.6, 96.7, 299.1, 125.9, -893.9, 280.7), abs=.06)
    r = zapata(9e9); assert -20e3*r.u[[0, 3], 1] == ap([65.6, 234.4], abs=.05)
    assert (r.caras(1)[3], -r.caras(3)[1]) == ap((72.7, 227.3), abs=.1)
    k = winkler(9e5, 4e4, 6.)/1e3
    assert k[[0, 0, 0, 0, 1, 1], [0, 1, 2, 3, 1, 3]] == ap([134.6, 219.7, -23.2, 110.8, 675, 245.3], abs=.05)
    A = condensar(winkler(9e5, 4e4, 1.), np.zeros(4), [0, 1])[0]
    assert (A[0, 0], A[0, 1], A[1, 1]) == ap((39911, -19936, 13287), abs=1)
    p, M, j = malla(380, 9.5)
    assert (p.min(), p.max(), M[j(1) - 1], M.min(), M[j(7) - 1]) == ap((104.2, 161.9, 155.3, -548, 820.8), abs=.1)


def test_rigida_a_mano():
    a, b = 131.25, 468.75
    M = lambda x: a*x*x/2 + (b - a)/8*x**3/6 - 900*np.maximum(x - 1, 0)
    x = np.linspace(1, 7, 6001)
    assert (M(1.), M(x).min(), M(7.)) == ap((72.7, -1202.3, 227.3), abs=.06)


def test_pilote():
    EI = 25e6*np.pi*.6**4/64; a = (2e4/4/EI)**.25
    assert (EI, a, 2e2*a/2e4*1e3, 50/a, 100/a*np.exp(-np.pi/4)*2**-.5) == ap((159043, .4211, 4.21, 118.7, 76.56), rel=5e-4)
    for L, u, v, M in ((2, 10.05, 2.74, 95.8), (4, 5.36, 2.29, 129), (6, 4.35, 2.19, 119.7), (10, 4.21, 2.11, 118.7)):
        k = winkler(EI, 2e4, L); c = np.linalg.solve(k[np.ix_([0, 2, 3], [0, 2, 3])], [100, 0, 0])
        assert (1e3*np.linalg.solve(k, [100, 0, 0, 0])[0], 1e3*c[0], k[1, [0, 2, 3]] @ c) == ap((u, v, M), abs=.051)
    for k, u, M in ((1e4, 7.08, 141.2), (4e4, 2.50, 99.85)):
        a = (k/4/EI)**.25; assert (2e5*a/k, 50/a) == ap((u, M), abs=.02)


@pytest.mark.parametrize("op, fila", [({}, (8.05, 62, 2193, 286, 2)), (dict(corte=False), (6.6, 66, 1974, 322, 2)),
    (dict(brazos=False), (25.1, 19, 4686, 65, 6)), (dict(dintel=.3), (10.9, 51, 2847, 202, 3)),
    (dict(k_base=5e6), (9.8, 79, 1234, 452, 1)), (dict(canto=.4), (10.1, 53, 2686, 220, 3)),
    (dict(canto=.9), (7.2, 67, 1900, 334, 2)), (dict(canto=1.2), (6.9, 69, 1776, 353, 2))])
def test_integrador(op, fila):
    m = muro_acoplado(**op); V = abs(m.V)
    assert (1e3*m.deriva[-1], 100*4.8*m.N[0]/11520, m.M[0, 0], V.max(), V.argmax() + 1) == ap(fila, abs=.51)
    assert 1e3*m.deriva[-1] == ap(fila[0], abs=.051)
    assert m.M[0].sum() + 4.8*m.N[0] == ap(11520) and V.sum() == ap(m.N[0])


def test_integrador_continuo():
    x = np.linspace(0, 24, 2401); T, q, a = continuo(x); i = q.argmax()
    assert (T[-1], 3*q[i], 24 - x[i], a*24) == ap((1523, 292, 6.7, 6.95), abs=.3)
    assert 1e3*muro_acoplado(dintel=1e-7).deriva[-1] == ap(35.1, abs=.05)
    assert [continuo(24., canto=h)[2]*24 for h in (.4, .9, 1.2)] == ap([4.33, 10.3, 13.0], abs=.01)


def test_ejercicios():
    k = timoshenko(1., 12/.75, 1.)
    assert np.linalg.solve(k[2:, 2:], [1, 0])[0] == ap((1 + .75/4)/3)
    assert condensar(k, np.zeros(4), [3])[0][1, 1] == ap(3/(1 + .75/4))
    e = lambda x: np.where(x < .5, 2., 1.)
    assert flexibilidad(e, 1., n=2)[0, 0] == ap(.1778, abs=5e-5)
    F = np.array([[3/16, -1/8], [-1/8, 5/16]]); assert np.linalg.inv(F)*11 == ap(np.array([[80, 32], [32, 48]]))
    c = lambda **o: Barra(1e10, 24e3, **o)
    m = Marco([(0, 0), (0, 4), (6, 4), (6, 0)], [(1, 2, c()), (2, 3, c(c=(.25, .25))), (4, 3, c())], fijos(1, 4), {(2, 0): 45})
    assert (1e3*m.u[1, 0], *m.nudos(1)[[2, 5]], abs(m.caras(2)[1])) == ap((7.42, 52.3, 37.7, 34.6), abs=.05)
    # columna corta
    kk = lambda h, GA: timoshenko(25e6*.4**4/12, GA, h)[0, 0] if GA else rigidez_viga(25e6*.4**4/12, h)[0, 0]
    for GA, l, s in ((None, 10.3, 279.3), (1e7*.16/1.2, 14.1, 271.7)):
        K = 2*kk(3., GA) + kk(1., GA); assert (300*kk(3., GA)/K, 300*kk(1., GA)/K) == ap((l, s), abs=.05)


def test_bloqueo():
    GA, EI = 1., 1e-7
    for n, lim in ((2, GA/4), (1, 4*EI)):
        t, p = np.polynomial.legendre.leggauss(n); k = np.diag([0, EI])
        for xi, w in zip((1 + t)/2, p/2):
            k = k + w*GA*np.outer([1, -xi], [1, -xi])
        assert 1/np.linalg.solve(k, [1, 0])[0] == ap(lim, rel=1e-4)
