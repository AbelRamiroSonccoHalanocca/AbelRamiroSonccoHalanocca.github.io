"""Capítulo 2: comprobación simbólica de demostraciones y tablas."""
import numpy as np
import pytest
import sympy as sp
from numpy.polynomial import Polynomial
from energia import integrar, ritz

x, L, EI, b, h, G, V = sp.symbols("x L EI b h G V", positive=True)
I = sp.integrate


def test_trabajos_virtuales_viga():
    # momento genérico y variación genérica; cargas dadas por el equilibrio
    c, d = sp.symbols("c0:5"), sp.symbols("d0:5")
    M = sum(ci*x**k for k, ci in enumerate(c)); dv = sum(di*x**k for k, di in enumerate(d))
    q, V_ = sp.diff(M, x, 2), sp.diff(M, x)
    ext = I(q*dv, (x, 0, L)) + V_.subs(x, 0)*dv.subs(x, 0) - M.subs(x, 0)*sp.diff(dv, x).subs(x, 0) \
        - V_.subs(x, L)*dv.subs(x, L) + M.subs(x, L)*sp.diff(dv, x).subs(x, L)
    assert sp.expand(I(sp.expand(M*sp.diff(dv, x, 2)), (x, 0, L)) - ext) == 0


def test_barra_axial():
    c, d = sp.symbols("c0:4"), sp.symbols("d0:4")
    N = sum(ci*x**k for k, ci in enumerate(c)); du = sum(di*x**k for k, di in enumerate(d))
    ext = I(sp.expand(-sp.diff(N, x)*du), (x, 0, L)) + (N*du).subs(x, L) - (N*du).subs(x, 0)
    assert sp.expand(I(sp.expand(N*sp.diff(du, x)), (x, 0, L)) - ext) == 0


def test_trabajos_virtuales_discreto():
    rng = np.random.default_rng(0)
    B, s, du = rng.normal(size=(5, 4)), rng.normal(size=5), rng.normal(size=4)
    assert du@(B.T@s) == pytest.approx((B@du)@s)


def test_minimo_cuadratico():
    rng = np.random.default_rng(1)
    C = rng.normal(size=(4, 4)); A = C@C.T + np.eye(4); f = rng.normal(size=4)
    u = np.linalg.solve(A, f); P = lambda z: z@A@z/2 - f@z
    assert P(u) == pytest.approx(-f@u/2)
    for e in rng.normal(size=(50, 4)):
        assert P(u + e) - P(u) == pytest.approx(e@A@e/2) and P(u + e) > P(u)


def test_area_de_corte():
    y = sp.symbols("y"); A = b*h
    tau = sp.Rational(3, 2)*V/A*(1 - 4*y**2/h**2)
    U = I(sp.expand(tau**2*b/(2*G)), (y, -h/2, h/2))
    assert sp.simplify(U - V**2/(2*G*sp.Rational(5, 6)*A)) == 0


def test_tabla_de_integrales():
    t, a, a1, a2, b1, b2 = sp.symbols("t a a1 a2 b1 b2"); R = sp.Rational
    par = 4*b*t*(1 - t)
    for f, r in ((a*b, 1), (a*b*t, R(1, 2)), (a*b*t**2, R(1, 3)), (a*t*b*(1 - t), R(1, 6)),
                 (a*par, R(2, 3)), (a*t*par, R(1, 3)), (a*t*b*t**2, R(1, 4))):
        assert sp.simplify(I(sp.expand(f), (t, 0, 1)) - r*a*b) == 0
    lin = I(sp.expand((a1*(1 - t) + a2*t)*(b1*(1 - t) + b2*t)), (t, 0, 1))
    assert sp.expand(lin - (2*a1*b1 + a1*b2 + a2*b1 + 2*a2*b2)/6) == 0


def test_ritz_cota_y_ortogonalidad():
    # la solución exacta (polinomio de grado 4) contiene a la de Ritz
    Lz, w, E = 5.0, 12.0, lambda s: 9e3 + 0*s
    base = [Polynomial([0]*k + [Lz**-k]) for k in range(2, 6)]
    q = lambda s: w + 0*s
    exacta = ritz(base, E, Lz, q)[1]
    assert exacta(Lz) == pytest.approx(w*Lz**4/8/9e3)
    U = lambda v: integrar(lambda s: E(s)*v.deriv(2)(s)**2, 0, Lz)/2
    C = lambda v: integrar(lambda s: w*v(s), 0, Lz)
    previo = 0
    for n in (1, 2, 3):
        v = ritz(base[:n], E, Lz, q)[1]
        assert U(exacta) - U(v) == pytest.approx(U(exacta - v), abs=1e-12)
        assert previo <= C(v) <= C(exacta)*(1 + 1e-12); previo = C(v)
