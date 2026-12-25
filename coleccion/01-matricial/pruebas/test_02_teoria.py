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


# --- Casos conductores: soporte de dos niveles (cap. 1) y voladizo L=3 m, P=20 kN, EI=18000 kN·m² ---
KC, FC = np.array([[60., -20], [-20, 30]]), np.array([20., 40])
SC = np.array([40., 20, 20]); BC = np.array([[1., 0], [-1, 1], [0, 1]])


def test_soporte_trabajos_y_energia():
    for du in ([1, 0], [0, 1], [1, 1], [3, -2]):
        assert np.dot(du, FC) == np.dot(BC @ du, SC)
    P = lambda *u: np.array(u) @ KC @ u/2 - FC @ u
    assert [round(P(*u), 2) for u in ((0, 0), (1, 1), (1.5, 3.5), (1, 2), (1.1, 2))] == [0, -35, -23.75, -50, -49.7]
    f2, f3, r = sp.symbols("f2 f3 x")
    U = (30*f2**2 + 40*f2*f3 + 60*f3**2)/sp.Integer(2800)
    v = {f2: 20, f3: 40}
    assert [U.diff(f2).subs(v), U.diff(f3).subs(v), U.subs(v)] == [1, 2, 50]
    W = (60 - r)**2/80 + (40 - r)**2/40 + r**2/20
    assert sp.solve(W.diff(r), r) == [20] and [W.subs(r, k) for k in (0, 10, 20, 30, 40)] == [85, sp.Rational(235, 4), 50, sp.Rational(235, 4), 85]
    F = np.linalg.inv(KC)
    a, c = np.array([20, 0]), np.array([0, 40])
    assert a @ F @ c == pytest.approx(c @ F @ a) == pytest.approx(11.43, abs=5e-3)


def test_voladizo_conductor():
    P, s = sp.symbols("P s", positive=True)
    M = -P*(L - x); v = P*(3*L*x**2 - x**3)/(6*EI)                       # descenso
    assert sp.simplify(-EI*v.diff(x, 2) - M) == 0
    n = {P: 20, L: 3, EI: 18000}
    assert v.subs(x, L).subs(n) == sp.Rational(1, 100) and v.diff(x).subs(x, L).subs(n) == sp.Rational(1, 200)
    assert v.subs(x, L/2).subs(n)*1000 == sp.Rational(25, 8) and sp.simplify(v.subs(x, L/2) - 5*P*L**3/48/EI) == 0
    assert sp.simplify(I(P*(s - L/2)*s, (s, L/2, L))/EI - 5*P*L**3/48/EI) == 0   # fuerza ficticia en la punta
    assert I(M**2/(2*EI), (x, 0, L)).subs(n) == sp.Rational(1, 10)               # 0.1 kN·m
    # Ritz con x² y con x², x³
    K = EI*sp.Matrix([[4*L, 6*L**2], [6*L**2, 12*L**3]]); f = P*sp.Matrix([L**2, L**3])
    g = [x**2, x**3]
    assert all(sp.simplify(K[i, j] - I(EI*g[i].diff(x, 2)*g[j].diff(x, 2), (x, 0, L))) == 0 for i in (0, 1) for j in (0, 1))
    a = sp.simplify(K.inv()*f)
    assert sp.simplify(a - sp.Matrix([P*L/(2*EI), -P/(6*EI)])) == sp.zeros(2, 1)
    v1 = P*L/(4*EI)*x**2
    assert v1.subs(x, L).subs(n)*1000 == sp.Rational(15, 2)
    U = lambda w: I(EI*w.diff(x, 2)**2/2, (x, 0, L)).subs(n)*1000
    assert [U(v), U(v1), sp.nsimplify(U(sp.expand(v - v1)))] == [100, 75, 25]


def test_corte_en_viga_uniforme():
    w, A, h_, r = sp.symbols("w A h r", positive=True)                    # r = E/G
    corte = 2*I(w*(L/2 - x)/2, (x, 0, L/2)); assert sp.simplify(corte - w*L**2/8) == 0
    flex = 5*w*L**4/384/(r*A*h_**2/12)
    q = sp.simplify(corte/(sp.Rational(5, 6)*A)/flex)
    assert sp.simplify(q - sp.Rational(24, 25)*r*h_**2/L**2) == 0
    assert [float(q.subs({r: 2.5, h_: 1, L: k})) for k in (20, 10, 5)] == pytest.approx([.006, .024, .096])


def test_energia_de_la_rebanada():
    y = sp.symbols("y"); N, M = sp.symbols("N M"); E = sp.symbols("E", positive=True)
    A, J = b*h, b*h**3/12
    u = I(sp.expand((N/A + M*y/J)**2/(2*E))*b, (y, -h/2, h/2))
    assert sp.simplify(u - N**2/(2*E*A) - M**2/(2*E*J)) == 0
