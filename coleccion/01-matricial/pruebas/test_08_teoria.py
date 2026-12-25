"""Capítulo 8: teoremas y programas."""
import numpy as np
import pytest
import sympy as sp
from elementos import (Barra, Marco, brazos, condensar, flexibilidad, rigidez, timoshenko, winkler)
from viga import Viga, equivalentes, rigidez_viga

ap, inf = pytest.approx, np.inf
FL = np.ix_([1, 2, 4, 5], [1, 2, 4, 5])


def test_schur():
    A = np.random.default_rng(3).normal(size=(6, 6)); K = A @ A.T; f = np.arange(6.)
    c, r = [1, 4], [0, 2, 3, 5]
    Ks, fs = condensar(K, f, c)
    assert np.linalg.solve(Ks, fs) == ap(np.linalg.solve(K, f)[r])
    assert np.linalg.eigvalsh(Ks).min() > 0 and np.linalg.eigvalsh(K[np.ix_(r, r)] - Ks).min() > -1e-9
    ur, uc = np.array([1, -2, .5, 3]), -np.linalg.solve(K[np.ix_(c, c)], K[np.ix_(c, r)] @ [1, -2, .5, 3])
    u = np.zeros(6); u[r] = ur; u[c] = uc
    assert u @ K @ u == ap(ur @ Ks @ ur)
    u[c] += .1; assert u @ K @ u > ur @ Ks @ ur


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6])
def test_gauss(n):
    t, p = np.polynomial.legendre.leggauss(n)
    assert (p > 0).all() and (abs(t) < 1).all()
    for g in range(2*n):
        assert p @ t**g == ap((1 + (-1)**g)/(g + 1), abs=1e-13)
    assert abs(p @ t**(2*n) - 2/(2*n + 1)) > 1e-5


def test_tabla_gauss():
    for n, t, p in ((2, .57735, 1), (3, .774597, 5/9), (4, .861136, .347855)):
        x, w = np.polynomial.legendre.leggauss(n)
        assert (x[-1], w[-1]) == ap((t, p), abs=1e-6)
    x = np.polynomial.legendre.leggauss(2)[0]
    assert (((1 + x)/2)**4).sum()/2 == ap(.19444, abs=1e-5)


def test_euler_y_timoshenko():
    assert rigidez(flexibilidad(2e4, 3), 3) == ap(rigidez_viga(2e4, 3))
    for GA in (1e3, 5e4, 1e8):
        k = rigidez(flexibilidad(2e4, 3, GA), 3)
        assert k == ap(timoshenko(2e4, GA, 3)) and np.linalg.matrix_rank(k, tol=1e-6) == 2
    assert timoshenko(1e9, 1., 3)[0, 0] == ap(1/3, rel=1e-6)


def test_timoshenko_ecuacion_diferencial():
    """Integra v' = giro - V/GA, giro' = M/EI con las fuerzas de la primera columna."""
    EI, GA, L = 2e4, 5e3, 3.
    for u in np.eye(4):
        f = timoshenko(EI, GA, L) @ u
        x = L; giro = u[1] + (-f[1]*x + f[0]*x*x/2)/EI
        v = u[0] + u[1]*x + (-f[1]*x*x/2 + f[0]*x**3/6)/EI - f[0]*x/GA
        assert (v, giro) == ap((u[2], u[3]), abs=1e-12)


def test_cargas():
    b = Barra(1e6, 2e4, q=-7, P=[(-11, 1.5), (-3, 3.7)])
    f = b.formar(5.)[1][[1, 2, 4, 5]]
    assert f == ap(equivalentes([("q", -7, -7), ("P", -11, 1.5), ("P", -3, 3.7)], 2e4, 5.))
    c = Barra(1e6, 2e4, GA=1e3, q=-7).formar(5.)[1][[1, 2, 4, 5]]
    assert c == ap(equivalentes([("q", -7, -7)], 2e4, 5.))


def test_semirrigida():
    L, EI = 6, 24e3
    for k1, k2 in ((8e3, 24e3), (inf, 5e3), (72e3, inf)):
        z1, z2 = [1/(1 + 3*EI/(k*L)) for k in (k1, k2)]
        N = 6*EI/L/(4 - z1*z2)*np.array([[2*z1, z1*z2], [z1*z2, 2*z2]])
        b = Barra(1, EI, giro=(k1, k2), q=-32); K, f = b.formar(L)
        assert K[np.ix_([2, 5], [2, 5])] == ap(N)
        assert (-f[2], f[5]) == ap(tuple(96*3*a*(2 - c)/(4 - z1*z2) for a, c in ((z1, z2), (z2, z1))))


def test_brazos():
    EI, GA, L, c1, c2 = 9e4, 8e4, 4.5, 1.5, .7
    kf = timoshenko(EI, GA, L); K = Barra(1, EI, GA, c=(c1, c2)).formar(L + c1 + c2)[0][FL]
    b, g = kf[0, 0], kf[0, 1]
    assert g == ap(b*L/2) and K == ap(brazos(c1, c2).T @ kf @ brazos(c1, c2))
    assert K[1, 1] == ap(kf[1, 1] + 2*g*c1 + b*c1**2) and K[1, 3] == ap(kf[1, 3] + g*(c1 + c2) + b*c1*c2)
    assert K[0] @ [0, 1, 0, 1] == ap(b*(L + c1 + c2)) and np.linalg.matrix_rank(K, tol=1e-6) == 2
    # el brazo es el límite de una barra muy rígida
    m = Marco([(0, 0), (1.5, 0), (6, 0)], [(1, 2, Barra(1, 1e12)), (2, 3, Barra(1, 9e4, q=-5))],
              {(1, d): 0 for d in range(3)} | {(3, 0): 0, (3, 1): 0})
    n = Marco([(0, 0), (6, 0)], [(1, 2, Barra(1, 9e4, c=(1.5, 0)))], {(1, d): 0 for d in range(3)} | {(2, 0): 0, (2, 1): 0},
              {(2, 2): 1.})
    assert n.u[1, 2] == ap(4.5/4/9e4) and m.u[2, 2] == ap(5*4.5**3/48/9e4, rel=1e-4)


def test_variable_frente_a_hermite():
    from numpy.polynomial.legendre import leggauss
    t, p = leggauss(12); x = (1 + t)/2
    for f in (lambda x: (1 - x/2)**3, lambda x: 1 + 3*x, lambda x: 1 + 0*x):
        N = np.array([12*x - 6, 6*x - 4, 6 - 12*x, 6*x - 2])
        kh, k = (N*p/2*f(x)) @ N.T, rigidez(flexibilidad(f, 1., n=12), 1.)
        w = np.linalg.eigvalsh(kh - k)
        assert w.min() > -1e-9 and (w.max() > .1) == (f(np.array([1.]))[0] != 1)


def test_winkler_simbolico():
    z = sp.symbols("z", positive=True)
    S, C, s, c = sp.sinh(z), sp.cosh(z), sp.sin(z), sp.cos(z)
    K = [C*c, (C*s + S*c)/2, S*s/2, (C*s - S*c)/4]
    cero = lambda e: sp.simplify(e.rewrite(sp.exp)) == 0
    assert all(cero(a.diff(z) - b) for a, b in zip(K, (-4*K[3], K[0], K[1], K[2])))
    assert cero(8*(K[2]**2 - K[1]*K[3]) - S**2 + s**2)
    assert cero(K[0]*K[1] + 4*K[2]*K[3] - (C*S + c*s)/2)
    for e in (K[1]**2 - K[0]*K[2], K[0]*K[2] + 4*K[3]**2):
        assert cero(e - (S**2 + s**2)/4)
    assert cero(K[1]*K[2] - K[0]*K[3] - (C*S - c*s)/4)
    D = S**2 - s**2
    assert sp.series(4*(C*S + c*s)/D, z, 0, 3).removeO().coeff(z, 1) == sp.Rational(13, 35)*4
    assert sp.series(2*(C*S - c*s)/D, z, 0, 5).removeO().coeff(z, 3) == sp.Rational(4, 105)


def test_winkler_ecuacion_diferencial():
    from scipy.integrate import solve_ivp
    EI, kw, L = 9e5, 4e4, 6.
    for u in np.eye(4):
        f = winkler(EI, kw, L) @ u
        r = solve_ivp(lambda x, y: [y[1], y[2]/EI, y[3], -kw*y[0]], (0, L), [u[0], u[1], -f[1], f[0]], rtol=1e-10, atol=1e-9)
        assert r.y[:2, -1] == ap(u[2:], abs=1e-6) and (-r.y[3, -1], r.y[2, -1]) == ap((f[2], f[3]), rel=1e-5, abs=1)


def test_vigas_largas():
    EI, kw = 9e5, 4e4; a = (kw/4/EI)**.25
    k = winkler(EI, kw, 20/a)
    assert (k[0, 0], k[0, 1], k[1, 1]) == ap((4*EI*a**3, 2*EI*a**2, 2*EI*a)) and abs(k[:2, 2:]).max() < 1
    assert 1/(2*k[0, 0]) == ap(a/2/kw) and k[1, 0]/(2*k[0, 0]) == ap(1/4/a)
    assert np.linalg.solve(k[:2, :2], [1, 0])[0] == ap(2*a/kw) and k[0, 1]/k[0, 0] == ap(1/2/a)
    for z, e, tol in ((1, .0004, 1e-4), (2, .0387, 1e-4), (3, .2208, 1e-4)):
        assert (12 + 13/35*4*z**4)/winkler(1, 4*z**4, 1)[0, 0] - 1 == ap(e, abs=tol)


def test_medio_continuo():
    from scipy.integrate import solve_bvp
    from muro_acoplado import continuo
    kb, l, h, EIs = 446428.57, 4.8, 3, 48.6e6
    a2 = kb/h*(l*l/EIs + 2/22.5e6)
    x = np.linspace(0, 24, 201)
    r = solve_bvp(lambda x, y: [y[1], a2*y[0] - kb*l/h/EIs*20*x*x], lambda a, b: [a[0], b[1]], x, np.zeros((2, 201)), tol=1e-8)
    T, q, a = continuo(x)
    assert r.sol(x)[0] == ap(T, abs=1e-3) and r.sol(x)[1] == ap(q, abs=1e-3) and a**2 == ap(a2)
    y = a*x; aH = a*24; f = kb*l*40/2/h/EIs/a2
    assert T == ap(f*(x*x + 2/a2*(1 - np.cosh(y) + (np.sinh(aH) - aH)/np.cosh(aH)*np.sinh(y))), abs=1e-4)


def test_medio_continuo_deformada():
    """La compatibilidad, con la elástica integrada: los labios de los dinteles no se separan."""
    from muro_acoplado import continuo
    x = np.linspace(0, 24, 4801); T, q, _ = continuo(x); d = x[1] - x[0]
    acum = lambda g: np.r_[np.cumsum(((g[1:] + g[:-1])/2*d)[::-1])[::-1], 0]
    giro = acum((20*x*x - 4.8*T)/48.6e6)
    assert giro*4.8 - q*3/446428.57 - acum(T)*2/22.5e6 == ap(np.zeros_like(x), abs=1e-8)
