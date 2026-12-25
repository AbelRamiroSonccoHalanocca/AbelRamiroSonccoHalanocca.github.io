"""Capítulo 7: valores impresos en los ejemplos y ejercicios."""
import numpy as np
import pytest
from edificio3d import edificio
from espacial import Espacial, ejes, parrilla
from secciones import canal, j_abierta, j_cerrada, j_rectangulo
from test_07_teoria import COL, balcon, fijos

ap = pytest.approx
G = 200e6/2.6


def test_balcon_conductor():
    p = balcon()
    assert 1e3*p.u[1, 2:5] == ap([-7.5, 10/3, 10/3])
    assert p.extremos(1)[[2, 3, 4, 8, 9, 10]] == ap([20, -10, -50, -20, 10, -10])


def test_secciones():
    J = j_cerrada(.0225, [(.6, .006)])
    assert G*J == ap(1558, abs=.5) and G*j_abierta([(.6, .006)]) == ap(3.32, abs=.005)
    assert J/j_abierta([(.6, .006)]) == ap(468.75) and 9/(2*.0225*.006)/1e3 == ap(33.3, abs=.05)
    assert 9*.006/4.32e-8/1e3 == ap(1250)


def test_ele():
    p = parrilla([(0, 0), (2, 0), (2, 1.5)], [(1, 2), (2, 3)], 2700, G*2.025e-5, fijos(1, g=3), nodales={(3, 0): -6})
    assert -1e3*p.u[2, 2] == ap(25.76, abs=.005) and abs(p.extremos(1)[[2, 3, 4]]) == ap([6, 9, 12])
    assert (6*8/8100, 6*3.375/8100, 9*2/(G*2.025e-5)*1.5) == ap((5.93e-3, 2.5e-3, 17.33e-3), abs=5e-6)
    assert 9*2/(G*4.32e-8)*1.5 == ap(8.1, abs=.05)


def test_cruz():
    ap0 = {(k, d): 0 for k, d in ((1, 0), (3, 0), (4, 0), (5, 0), (1, 1), (3, 1), (4, 2), (5, 2))}
    p = parrilla([(-3, 0), (0, 0), (3, 0), (0, -4.5), (0, 4.5)], [(1, 2), (2, 3), (4, 2), (2, 5)], 24e3, 1., ap0,
                 nodales={(2, 0): -70})
    assert -1e3*p.u[1, 2] == ap(10.125) and abs(p.extremos(1)[[2, 10]]) == ap([27, 81])
    assert abs(p.extremos(3)[[2, 10]]) == ap([8, 36])


def test_orientacion():
    q = np.array([0, 0, -10])
    R, _ = ejes((0, 0, 0), (2, 3, 6)); R30, _ = ejes((0, 0, 0), (2, 3, 6), gamma=30)
    assert R == ap(np.array([[.2857, .4286, .8571], [-.8321, .5547, 0], [-.4755, -.7132, .5151]]), abs=6e-5)
    assert R @ q == ap([-8.57, 0, -5.15], abs=.005) and R30 @ q == ap([-8.57, -2.58, -4.46], abs=.006)
    R, L = ejes((0, 0, 0), (0, 4, 3))
    assert L == 5 and R @ q == ap([-6, 0, -8]) and R @ [5, 0, 0] == ap([0, -5, 0])


@pytest.mark.parametrize("f, fila", [(1e-6, (0, 0, 75, 45)), (.1, (3.2, 6.4, 71.9, 46)), (1, (17.6, 35.2, 58.4, 50.3)),
                                     (1e4, (35.4, 70.7, 43.8, 55.6))])
def test_borde(f, fila):
    s = 25e6*.25*.4**3/12
    p = parrilla([(0, 0), (3, 0), (6, 0), (3, 5)], [(1, 2), (2, 3), (2, 4)], [78125, 78125, s],
                 [COL[1]*f, COL[1]*f, 1e-6], {**fijos(1, 3, g=3), (4, 0): 0}, {3: 24})
    RD = p.reacciones[4, 2]
    assert (p.extremos(1)[3], -p.extremos(3)[4], RD**2/48, -p.extremos(1)[4]) == ap(fila, abs=.06)
    if f == 1:
        assert 1e3*p.u[1, 2:4] == ap([-.965, -1.798], abs=6e-4) and RD == ap(53, abs=.05)


def test_correa():
    a = {(1, d): 0 for d in range(4)} | {(3, 1): 0, (3, 2): 0}
    q = [("g", 0, 0, -1.5)]
    p = Espacial([(0, 0, 0), (2, 0, 0), (4, 0, 0)], [(1, 2), (2, 3)], (1e5, 1., 500, 70.3125), a, {1: q, 2: q},
                 gamma={1: 20, 2: 20})
    assert abs(1e3*p.u[1, 1:3]) == ap([19.6, 17.1], abs=.06)
    M = abs(p.esfuerzos(1, 2.)[4:])
    assert M == ap([2.82, 1.03], abs=.005) and M[0]*.1/5e-5/1e3 + M[1]*.0375/7.03125e-6/1e3 == ap(11.1, abs=.02)
    assert abs(p.partes[0][0] @ p.u[1, :3])[1:]*1e3 == ap([24.3, 9.4], abs=.05)


def test_canal():
    I, e, J, Iw = canal(.2, .075, .01, .006)
    T, GJ = 5*e, G*J
    lam = np.sqrt(GJ/200e6/Iw)
    assert (I*1e12, 1e3*e, J*1e12, Iw*1e18, GJ, lam) == ap((1.9e7, 29.6, 64400, 1.147e10, 4.954, 1.469), rel=1e-3)
    assert 1e3*T*2/GJ == ap(59.8, abs=.05) and 1e3*T*2/GJ*(1 - np.tanh(2*lam)/2/lam) == ap(39.5, abs=.05)
    tpp = T/GJ*lam*np.tanh(2*lam)
    assert tpp == ap(.0437, abs=5e-5) and 200e3*.1*(.075 - e)*tpp == ap(39.6, abs=.06) and 1/I/1e3 == ap(52.6, abs=.05)
    m = 8*e
    assert (m*2, m*16/8/GJ) == ap((.474, .0956), abs=5e-4)
    Jc = j_cerrada(.03, [(.15, .01)]*2 + [(.2, .006)]*2)
    assert G*Jc == ap(2865, abs=.5) and .6*16/8/(G*Jc) == ap(4.19e-4, abs=1e-6) and Jc/J == ap(578, abs=.5)


def arco(n, fin, razon):
    a = np.linspace(0, fin, n + 1)
    return parrilla([(3*np.cos(t), 3*np.sin(t)) for t in a], [(i, i + 1) for i in range(1, n + 1)], 2e4, 2e4*razon,
                    fijos(1, n + 1, g=3), {e: 10 for e in range(1, n + 1)})


@pytest.mark.parametrize("n, fila", [(2, (10, 63.64, 49.5, 15.75)), (4, (19.45, 83.15, 33.57, 15.16)),
                                     (8, (23.19, 88.27, 28.55, 16.32)), (16, (24.23, 89.57, 27.23, 16.71)),
                                     (32, (24.5, 89.89, 26.89, 16.81))])
def test_curva(n, fila):
    p = arco(n, np.pi, .5)
    L, m = p.partes[0][1], n//2
    assert (-p.esfuerzos(m, L)[4], p.reacciones[1, 3], p.reacciones[1, 4], -1e3*p.u[m, 2]) == ap(fila, abs=.006)


def test_curva_exacta():
    from scipy.integrate import quad
    M0 = 90*(4/np.pi - 1)
    M, T = lambda x: M0*np.cos(x) - 90*(1 - np.cos(x)), lambda x: M0*np.sin(x) - 90*(x - np.sin(x))
    for r in (.1, .5, 3):
        assert quad(lambda x: M(x)*np.cos(x) + T(x)*np.sin(x)/r, 0, np.pi/2)[0] == ap(0, abs=1e-9)
        p = arco(64, np.pi, r)
        assert p.esfuerzos(32, p.partes[31][1])[4] == ap(-M0, abs=.05)
    d = quad(lambda x: -(M(x)*np.sin(x) + 2*T(x)*(1 - np.cos(x)))*3/2/2e4*3, 0, np.pi/2)[0]
    assert (M0, T(np.pi/2), 2e3*d) == ap((24.59, -26.78, 16.85), abs=.006)
    for r, (a, b) in {.1: (6.73, 21.6), .5: (8.0, 20.7), 1: (8.42, 20.4), 10: (8.95, 20.0)}.items():
        p = arco(64, np.pi/2, r)
        # en el apoyo 1 la tangente es el eje y: el flector es la reacción en x
        assert (-p.esfuerzos(32, p.partes[0][1])[4], p.reacciones[1, 3]) == ap((a, b), abs=.051)


E1 = dict(a=5, b=8, alturas=(4, 3), columna=COL, viga=COL)
ORIG, MEJ, FX, FY = (0, 0, 90, 90), (0, 90, 0, 90), [(60, 0), (100, 0)], [(0, 60), (0, 100)]


def test_integrador_estimacion():
    kf, kd = 12*78125/64, 12*28125/64
    s = 2*(kf + kd); y = 8*2*kd/s; e = 4 - y
    K = 2*kf*y**2 + 2*kd*(8 - y)**2 + s*2.5**2
    U, t = 160/s, 160*e/K
    assert (y, e, K, 1e3*U, 1e4*t) == ap((2.12, 1.88, 745400, 4.02, 4.04), rel=2e-3)
    assert (1e3*(U - y*t), 1e3*(U + (8 - y)*t)) == ap((3.16, 6.39), abs=.006)
    assert (2*kf*(U - y*t), 2*kd*(U + (8 - y)*t), 160*2*kd/s) == ap((92.6, 67.4, 42.4), abs=.06)


def test_integrador():
    p = edificio(**E1, giros=ORIG, F=FX)
    assert 1e3*p.u[[4, 7, 8, 11], 0] == ap([5.19, 8.62, 8.36, 12.83], abs=.005)
    assert 1e3*p.pisos[:, [0, 2]].ravel() == ap([6.91, -.428, 10.59, -.559], abs=.005)
    R = np.array([[p.reacciones[n, d] for d in range(6)] for n in range(1, 5)])
    assert -R[:, 0] == ap([45.3, 45.3, 34.7, 34.7], abs=.05) and -R[:, 1] == ap([4.5, -4.5, -10.1, 10.1], abs=.05)
    assert -R[:, 2] == ap([61.3, -61.3, -51.7, 51.7], abs=.05) and R[:, 5] == ap(np.full(4, 3.14), abs=.005)
    assert abs(R[:, 3]) == ap([9.7, 9.7, 24, 24], abs=.05) and abs(R[:, 4]) == ap([111.2, 111.2, 76.5, 76.5], abs=.05)
    X = p.xyz[:4] - [2.5, 4, 0]
    M = (np.cross(X, R[:, :3]) + R[:, 3:]).sum(0)
    assert M == ap([0, -940, 0], abs=1e-6)


@pytest.mark.parametrize("giros, e, fila", [
    (ORIG, 0, (12.83, 8.62, .559, 111.2, 76.5)), (ORIG, .4, (13.78, 9.26, .740, 117.7, 82.3)),
    (MEJ, 0, (10.0, 6.31, 0, 134.1, 56.5)), (MEJ, .4, (10.69, 6.75, .171, 143.3, 60.4))])
def test_mejora(giros, e, fila):
    r = []
    for s in {-e, e}:
        p = edificio(**E1, giros=giros, F=FX, excentricidad=s)
        m = {0: [], 90: []}
        for c, g in enumerate(giros, 1):
            m[g].append(abs(p.reacciones[c, 4]))
        r.append((1e3*p.u[8:, 0].max(), 1e3*p.u[4:8, 0].max(), 1e3*abs(p.pisos[1, 2]), max(m[0]), max(m[90])))
    assert np.max(r, 0) == ap(fila, abs=.06) and np.max(r, 0)[:3] == ap(fila[:3], abs=.006)


def test_ejercicios_edificio():
    for g, fila in ((ORIG, (12.07, 11.79, 12.35, .113)), (MEJ, (12.03, 11.76, 12.29, .107))):
        a, b = (edificio(**E1, giros=g, F=FY, excentricidad=e) for e in (0, .25))
        assert (1e3*a.u[8, 1], 1e3*b.u[8, 1], 1e3*b.u[9, 1], 1e3*b.pisos[1, 2]) == ap(fila, abs=.006)
    p = edificio(**E1, giros=ORIG, F=FX, diafragma=False)
    assert 1e3*p.u[[4, 8, 7, 11], 0] == ap([4.93, 8.07, 9.24, 13.44], abs=.006)
    assert [-p.reacciones[c] for c in ((1, 0), (4, 0), (1, 4), (4, 4))] == ap([42.5, 37.5, 104.8, 82.5], abs=.05)
    assert 1e3*edificio(**E1, giros=MEJ, F=FX, diafragma=False).u[8:, 0] == ap(np.full(4, 10.0), abs=.01)


def test_ejercicios_balcon():
    p = balcon(nodales={}, cargas={1: 20, 2: 20})
    assert 1e3*p.u[1, 2:5] == ap([-8.75, 3.333, 3.333], abs=.001) and p.extremos(1)[[3, 4, 8, 10]] == ap([-10, -80, 0, -10], abs=1e-9)
    p = balcon(nodales={}, apoyos={**fijos(1, 3, g=3), (3, 0): -.01})
    assert 1e3*p.u[1, 2:5] == ap([-5, -2.222, 2.222], abs=.001)
    assert p.extremos(1)[[2, 3, 4, 10]] == ap([13.33, 6.67, -33.33, -6.67], abs=.005)


def test_marquesina():
    q = [("t", 10.)]
    p = Espacial([(0, 0, 0), (3, 0, 0), (6, 0, 0)], [(1, 2), (2, 3)], COL, fijos(1, 3), {1: q, 2: q})
    assert p.u[1, 3] == ap(1.53e-3, abs=5e-6) and p.esfuerzos(1, 0)[3] == ap(30)
