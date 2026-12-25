"""Capítulo 1: respuestas del apéndice de soluciones."""
import numpy as np
import sympy as sp
from edificio import cadena, columna, diagonal
from matricial import diagnostico, ensamblar, resolver
from pilote import discreto, rigidez_exacta
from test_01_ejemplos import FIJOS, RED, ap, cerca


def test_1_mixto():
    u, _, s = resolver(3, [(1, 2, 60), (1, 2, 40), (2, 3, 150)], {3: 90}, {1: 0})
    cerca(u, [0, .9, 1.5]); cerca(s, [54, 36, 90])


def test_2_ensamble():
    el = [(1, 2, 10), (2, 3, 20), (2, 4, 30), (3, 4, 40)]
    cerca(ensamblar(4, el), [[10, -10, 0, 0], [-10, 60, -20, -30], [0, -20, 60, -40], [0, -30, -40, 70]])
    cerca(resolver(4, el, {4: 12}, {1: 0})[0], [0, 1.2, 1.385, 1.477])


def test_3_posicion():
    a, L, P, EA = sp.symbols("a L P EA", positive=True)
    u = P/(EA/a + EA/(L - a))
    assert sp.simplify(u - P*a*(L - a)/(EA*L)) == 0
    assert sp.solve(sp.simplify(u).diff(a), a) == [L/2] and sp.simplify(u.subs(a, L/2) - P*L/(4*EA)) == 0


def test_4_portico():
    k = columna(25e9, .35**4/12, 3.2)/1e6
    cerca([k, 120/(3*k), 3*k], [11.45, 3.49, 34.35], .006)
    assert 3*k*1e6/diagonal(200e9, 1, 4, 3.2)*1e6 == ap(1443, abs=1)


def test_5_apoyo():
    u, r, s = resolver(4, RED, {}, {1: 0, 4: .4})
    cerca(u[1:3], [.1212, .2242], 6e-5); cerca(s, [24.24, 10.30, 33.64, 43.94, 13.94], .006)
    cerca(r, [-57.88, 0, 0, 57.88], .006)


def test_6_conteo():
    el = [(1, 2, 1), (2, 3, 1), (1, 3, 1), (4, 5, 1), (5, 6, 1)]
    assert diagnostico(6, el, {1: 0}) == {"hiperestaticidad": 1, "mecanismos": 1}


def test_8_nudo_interior():
    k1, k2, P, u1, u3 = sp.symbols("k1 k2 P u1 u3")
    u2 = (P + k1*u1 + k2*u3)/(k1 + k2)
    k = k1*k2/(k1 + k2)
    assert sp.simplify(k1*(u1 - u2) - (k*(u1 - u3) - P*k1/(k1 + k2))) == 0
    assert sp.simplify(k2*(u3 - u2) - (k*(u3 - u1) - P*k2/(k1 + k2))) == 0


def test_9_flexibilidad():
    k = [8*columna(25e9, .4**4/12, h)/1e6 for h in (4, 3, 3, 3)]
    F = np.linalg.inv(ensamblar(5, cadena(k))[1:, 1:])
    G = [[sum(1/x for x in k[:min(i, j)]) for j in range(1, 5)] for i in range(1, 5)]
    assert np.allclose(F, G)
    cerca(1e3*F, [[12.5]*4, [12.5] + [17.773]*3, [12.5, 17.773, 23.047, 23.047], [12.5, 17.773, 23.047, 28.320]])
    cerca(F[3] @ [100, 200, 300, 400], 23.05, .006)


def test_10_diafragma():
    d = sp.symbols("d", positive=True)
    assert sp.solve(30*300*(15 + 4*d)/(4*(450 + 75*d)) - sp.Rational(95, 100)*120, d) == [39]


def test_11_falla():
    el = [e for i, e in enumerate(RED) if i != 2]
    u, _, s = resolver(4, el, {2: 40, 3: 130}, FIJOS)
    cerca(u[1:3], [.24, .44]); cerca(s, [48, 20, -110, -12])
    assert diagnostico(4, el, FIJOS)["hiperestaticidad"] == 2


def test_12_punta():
    K = rigidez_exacta(4000, 12, 40, 200)
    assert K == ap(376.5, abs=.05) and 1/discreto(48, 4000, 12, 40, kb=200)[0] == ap(K, rel=1e-4)
    z, l, L, b = sp.symbols("z lambda L beta", positive=True)
    C = sp.symbols("C")
    u = sp.cosh(l*z) + C*sp.sinh(l*z)
    c = sp.solve(u.diff(z).subs(z, L) + b*l*u.subs(z, L), C)[0]
    t = sp.tanh(l*L)
    assert sp.simplify((-c - (t + b)/(1 + b*t)).rewrite(sp.exp)) == 0


def test_13_paradoja():
    u0 = resolver(3, [(1, 2, 100), (1, 3, 100)], {2: 50}, {1: 0})[0]
    u = resolver(3, [(1, 2, 100), (1, 3, 100), (2, 3, 100)], {2: 50}, {1: 0})[0]
    cerca(u0, [0, .5, 0]); cerca(u, [0, .333, .167])
    assert 50*u[1] < 50*u0[1]


def test_14_programa():
    k = [200 - 10*i for i in range(10)]
    u = resolver(11, cadena(k), {p + 1: 10*p for p in range(1, 11)}, {1: 0})[0]
    d = np.diff(u)
    cerca([u[-1], d.max()], [23.84, 2.89], .006)
    assert d.argmax() + 1 == 3 and round(3000/d.max()) == 1038
