"""Capítulo 2: valores impresos en los ejemplos resueltos."""
import numpy as np
import pytest
import sympy as sp
from numpy.polynomial import Polynomial
from scipy.optimize import brentq
from energia import carga_unitaria, integrar, ritz

ap = pytest.approx
x, t, L, EI, w, P, R = sp.symbols("x t L EI w P R", positive=True)
Q, I = sp.Rational, sp.integrate


def test_armadura_por_equilibrio_y_rigidez():
    # solución independiente: matriz de rigidez de dos barras
    c = [(1, 0, 160000/4), (.8, .6, 400000/5)]
    K = sum(k*np.outer((a, b), (a, b)) for a, b, k in c)
    u = np.linalg.solve(K, [0, -60])*1e3
    assert u == ap([2.0, -4.75])
    assert 80**2*4/320000 + 100**2*5/800000 == ap(.1425)


def test_viga_simple():
    M = w*x*(L - x)/2
    assert sp.simplify(2*I(sp.expand(M*x/2), (x, 0, L/2)) - 5*w*L**4/384) == 0
    assert sp.simplify(I(sp.expand(M*(1 - x/L)), (x, 0, L)) - w*L**3/24) == 0
    assert 5*20*6**4/384/45000 == ap(.0075) and 20*6**3/24/45000 == ap(.004)


def test_columna_con_mensula():
    e, a, h, p = 4e4, 2.5, 4., 20.
    assert 1e3*p*a**3/3/e == ap(2.604, abs=1e-3) and 1e3*p*a*a*h/e == ap(12.5)
    assert 1e3*(p*a**3/3 + p*a*a*h)/e == ap(15.10, abs=.005) and 1e3*p*a*h*h/2/e == ap(10)
    assert 12.5/15.104 == ap(.83, abs=.005)


def test_viga_apuntalada():
    m = Q(3, 8)*t - t**2/2
    assert I(m*t, (t, 0, 1)) == 0 and m.subs(t, 1) == -Q(1, 8)
    assert -I(sp.expand((t - Q(1, 2))*m), (t, Q(1, 2), 1)) == Q(1, 192)
    assert I(sp.expand(t/2*m), (t, 0, Q(1, 2))) == Q(1, 256)
    assert I(sp.expand((1 - t)/2*m), (t, Q(1, 2), 1)) == Q(1, 768)
    F = -t**4/8 + Q(5, 24)*t**3 - Q(3, 32)*t**2
    assert F.subs(t, 1) == -Q(1, 96) and F.subs(t, Q(1, 2)) == -Q(1, 192)
    assert Q(1, 192)/Q(5, 384) == Q(2, 5)


def test_cable():
    d, EA, p = .15, 4000., .108
    N = EA*d**2/50
    assert N == ap(1.8) and 2*N*d/5 == ap(p) and N**2*5/EA == ap(p*d/4) == ap(4.05e-3)
    s = sp.symbols("s", positive=True); delta = L*(s/EI)**Q(1, 3)
    assert sp.simplify(sp.diff(Q(3, 4)*s*delta, s) - delta) == 0
    assert sp.simplify(sp.diff(s*delta/4, s) - delta/3) == 0
    g = lambda y: 2*EA*(np.hypot(5, y) - 5)/5*y/np.hypot(5, y) - p
    assert brentq(g, .1, .2) == ap(.15003, abs=5e-6)


def test_ensayo():
    assert 80*.033 + 120*.048 + 60*.033 == ap(10.38)
    e = 100*12**3/48/.0048
    assert e == ap(750000) and 1e3*100*3*(3*144 - 36)/48/e == ap(3.30)
    # simetría de la flexibilidad por integración directa
    def f(a, b):
        m = lambda c: (lambda s: np.where(s < c, s*(12 - c)/12, c*(12 - s)/12))
        return integrar(lambda s: m(a)(s)*m(b)(s), 0, 12)/e
    assert 1e3*f(3, 6) == ap(.033) and f(3, 6) == ap(f(6, 3))


def test_serie_de_senos():
    for N, d, m in ((1, .9855, .8106), (3, .9977, .9006), (5, .9993, .9331)):
        n = np.arange(1, N + 1, 2)
        assert 96/np.pi**4*sum(1./n**4) == ap(d, abs=6e-5)
        assert 8/np.pi**2*sum(1./n**2) == ap(m, abs=6e-5)
    assert 4/np.pi**5*384/5 == ap(1.0039, abs=6e-5) and 8/np.pi**6*120 == ap(.9986, abs=6e-5)
    assert sp.simplify(I(sp.expand((w*x*(L - x)/2)**2), (x, 0, L)) - w**2*L**5/120) == 0


def test_muros():
    k = []
    for lw in (4, 2):
        fl, co = 27/(3*25e6*.2*lw**3/12), 3/(1e7*5/6*.2*lw); k.append(1e-3/(fl + co))
    assert k == ap([1269.8, 277.8], abs=.05)
    u = 600/sum(k)
    assert u == ap(.3877, abs=5e-5) and k[0]*u == ap(492.3, abs=.05) and k[1]*u == ap(107.7, abs=.05)
    assert k[0]/k[1] == ap(4.57, abs=.005) and .45/.7875 == ap(.57, abs=.005)
    assert 1 - 600/9/(k[1]*u) == ap(.38, abs=.005)


def test_mensula():
    l, q, p = 6., 30., 50.
    E = lambda s: 25e6*.4*(1 - .5*s/l)**3/12
    M = lambda s: -p*(l - s) - q*(l - s)**2/2; M1 = lambda s: -(l - s)
    d, c = carga_unitaria(M, M1, E, 0, l), carga_unitaria(M1, M1, E, 0, l)
    assert 1e3*d == ap(15.57, abs=.005) and 1e3*c == ap(.14131, abs=5e-6)
    i2, i3 = float(sp.log(2)) - .625, 2.125 - 3*float(sp.log(2))
    assert d == ap(p*216/E(l)*i2 + q*1296/2/E(l)*i3)
    r = d/c
    assert r == ap(110.2, abs=.05) and -840 + 6*r == ap(-179, abs=.05)
    assert (r - p)/q == ap(2.01, abs=.005) and (r - p)**2/2/q == ap(60.3, abs=.05)
    U = integrar(lambda s: M(s)**2/E(s), 0, l)/2
    assert U == ap(.8863, abs=5e-5)
    for n, punta, pi, m0 in ((1, 15.21, .8364, -704), (2, 15.39, .8798, -920), (3, 15.55, .8860, -819)):
        a, v = ritz([Polynomial([0]*(j + 2) + [l**-(j + 2)]) for j in range(n)], E, l,
                    lambda s: q + 0*s, [(l, p)])
        assert 1e3*v(l) == ap(punta, abs=.005) and -E(0)*v.deriv(2)(0) == ap(m0, abs=.5)
        assert (integrar(lambda s: q*v(s), 0, l) + p*v(l))/2 == ap(pi, abs=6e-5)
        if n == 2:
            assert 1e3*a == ap([19.87, -4.48], abs=.005)
    for hc, esp in ((.5, 81.2), (1, 10.2)):
        e = 25e6*.4*hc**3/12
        assert 1e3*(p*216/3 + q*1296/8)/e == ap(esp, abs=.05)
    s = 1 - t/2
    assert [I(sp.expand(t**j*s**3), (t, 0, 1)) for j in range(3)] == [Q(15, 32), Q(13, 80), Q(7, 80)]


def test_detalles_de_la_ampliacion():
    assert 2.0*.8 - 4.75*.6 == pytest.approx(-1.25) and .96*2.5/144 == pytest.approx(.0167, abs=1e-4)
    s, R, w, L = sp.symbols("s R w L", positive=True)
    M = 3*w*L/8*s - w*s**2/2
    assert sp.solve(M.diff(s), s) == [3*L/8] and sp.simplify(M.subs(s, 3*L/8) - 9*w*L**2/128) == 0
    assert 4/np.pi**5 == pytest.approx(.013071, abs=1e-6) and 8/np.pi**6 == pytest.approx(.0083213, abs=1e-7)
    K = 833333.33/216*np.array([[15/8, 39/20], [39/20, 63/20]]); a = np.linalg.solve(K, [110., 95])
    assert a*1e3 == pytest.approx([19.87, -4.48], abs=5e-3) and np.linalg.det(K) == pytest.approx(3.1313e7, rel=1e-4)
    assert -110**2/(2*K[0, 0]) == pytest.approx(-.836, abs=5e-4) and 833333.33*2*a[0]/36 == pytest.approx(920, abs=.5)
    assert 27/(3*25e3*1.0667) == pytest.approx(3.375e-4, rel=1e-3) and 3/(1e4*.6667) == pytest.approx(4.5e-4, rel=1e-3)
