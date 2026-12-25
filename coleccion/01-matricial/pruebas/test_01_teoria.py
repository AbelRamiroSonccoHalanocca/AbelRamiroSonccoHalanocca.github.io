"""Capítulo 1: demostraciones clave, en forma simbólica y con redes aleatorias."""
import numpy as np
import pytest
import sympy as sp
from matricial import compatibilidad, diagnostico, ensamblar, resolver, separar


def red_aleatoria(semilla, n=7):
    g = np.random.default_rng(semilla)
    el = [(i, int(g.integers(1, i)), float(g.uniform(10, 300))) for i in range(2, n + 1)]
    while len(el) < 12:
        i, j = g.choice(np.arange(1, n + 1), 2, replace=False)
        el.append((int(i), int(j), float(g.uniform(10, 300))))
    return el, g


def test_columna_y_elastica():
    x, h, D, EI = sp.symbols("x h Delta EI", positive=True)
    v = D*(3*x**2/h**2 - 2*x**3/h**3)
    assert v.diff(x, 4) == 0
    assert [v.subs(x, 0), v.diff(x).subs(x, 0), sp.simplify(v.diff(x).subs(x, h))] == [0, 0, 0]
    assert sp.simplify(v.subs(x, h) - D) == 0
    assert sp.simplify(EI*v.diff(x, 3) + 12*EI*D/h**3) == 0


def test_completar_cuadrado():
    a, b, c, x, y = sp.symbols("a b c x y", positive=True)
    q = a*x**2 + 2*b*x*y + c*y**2
    assert sp.simplify(q - (a*(x + b*y/a)**2 + (a*c - b**2)/a*y**2)) == 0


@pytest.mark.parametrize("semilla", range(5))
def test_ensamblaje_nucleo_y_filas(semilla):
    el, _ = red_aleatoria(semilla)
    B, S = compatibilidad(7, el), np.diag([k for *_, k in el])
    K = ensamblar(7, el)
    assert np.allclose(K, B.T @ S @ B) and np.allclose(K, K.T)
    assert np.allclose(K.sum(axis=1), 0)
    w = np.linalg.eigvalsh(K)
    assert abs(w[0]) < 1e-9 and w[1] > 1e-6            # una parte conexa: núcleo de dimensión 1


def test_nucleo_con_dos_partes():
    K = ensamblar(5, [(1, 2, 3.), (3, 4, 5.), (4, 5, 7.)])
    assert 5 - np.linalg.matrix_rank(K) == 2


@pytest.mark.parametrize("semilla", range(5))
def test_equilibrio_energia_superposicion_monotonia(semilla):
    el, g = red_aleatoria(semilla)
    f1 = {i: float(g.normal(0, 50)) for i in range(2, 7)}
    f2 = {i: float(g.normal(0, 50)) for i in range(2, 7)}
    ap = {1: 0.0, 7: 0.0}
    u1, r1, s1 = resolver(7, el, f1, ap)
    F = np.array([f1.get(i, 0) for i in range(1, 8)])
    assert np.allclose(compatibilidad(7, el).T @ s1, F + r1)
    assert abs(F.sum() + r1.sum()) < 1e-9
    k = np.array([e[2] for e in el])
    assert F @ u1/2 == pytest.approx(np.sum(s1**2/(2*k)))
    ap2 = {1: 0.3, 7: -0.2}
    u2, r2, s2 = resolver(7, el, f2, ap2)
    u, r, s = resolver(7, el, {i: 2*f1[i] - 3*f2[i] for i in f1}, {1: -0.9, 7: 0.6})
    assert np.allclose(u, 2*u1 - 3*u2) and np.allclose(r, 2*r1 - 3*r2) and np.allclose(s, 2*s1 - 3*s2)
    u3 = resolver(7, el + [(3, 5, 80.0)], f1, ap)[0]
    assert F @ u3 <= F @ u1 + 1e-12


def test_identidad_de_monotonia():
    a, b, c, f1, f2, v1, v2 = sp.symbols("a b c f1 f2 v1 v2")
    A, f, v = sp.Matrix([[a, b], [b, c]]), sp.Matrix([f1, f2]), sp.Matrix([v1, v2])
    u = A.inv()*f
    izq = (2*f.T*v - v.T*A*v)[0]
    der = (f.T*A.inv()*f - (v - u).T*A*(v - u))[0]
    assert sp.simplify(izq - der) == 0


def test_isostatica_no_depende_de_rigideces():
    F, ap = {2: 5., 3: -8., 4: 11.}, {1: 0.0}
    s = [resolver(4, [(1, 2, a), (2, 3, b), (2, 4, c)], F, ap)[2] for a, b, c in ((1, 2, 3), (90, 7, 40))]
    assert np.allclose(*s)


def test_estabilidad_y_conteo():
    el = [(1, 2, 1.), (2, 3, 1.), (4, 5, 1.)]
    with pytest.raises(ValueError):
        resolver(5, el, {2: 1.0}, {1: 0.0})
    for apoyos in ({1: 0}, {1: 0, 4: 0}, {1: 0, 3: 0, 5: 0}):
        d = diagnostico(5, el, apoyos)
        assert d["hiperestaticidad"] - d["mecanismos"] == len(el) - len(separar(5, apoyos)[0])


# --- Caso conductor: soporte de dos niveles con tirante de la base al nivel 2 ---
COND = [(1, 2, 40.), (2, 3, 20.), (1, 3, 10.)]


def test_conductor_matrices_y_solucion():
    B = compatibilidad(3, COND)
    assert B.tolist() == [[-1, 1, 0], [0, -1, 1], [-1, 0, 1]] and np.linalg.matrix_rank(B) == 2
    assert np.allclose(B @ [1, 1, 1], 0)
    assert ensamblar(3, COND).tolist() == [[50, -40, -10], [-40, 60, -20], [-10, -20, 30]]
    u, r, s = resolver(3, COND, {2: 20, 3: 40}, {1: 0})
    assert np.allclose(u, [0, 1, 2]) and np.allclose(s, [40, 20, 20]) and r[0] == pytest.approx(-60)
    assert np.sum(s**2/(2*np.array([40, 20, 10]))) == pytest.approx(50)
    assert np.allclose(resolver(3, COND, {}, {1: 0.5})[0], 0.5)          # la base se mueve: sin fuerzas
    assert np.allclose(np.linalg.inv([[60, -20], [-20, 30]])*1400, [[30, 20], [20, 60]])
    uA, uB = resolver(3, COND, {2: 20}, {1: 0})[0], resolver(3, COND, {3: 40}, {1: 0})[0]
    assert uA[1:].round(3).tolist() == [0.429, 0.286] and uB[1:].round(3).tolist() == [0.571, 1.714]


def test_conductor_cholesky():
    A, f = np.array([[60., -20], [-20, 30]]), np.array([20., 40])
    R = np.linalg.cholesky(A).T
    y = np.linalg.solve(R.T, f)
    assert R.round(3).tolist() == [[7.746, -2.582], [0, 4.830]] and y.round(3).tolist() == [2.582, 9.661]
    assert np.allclose(np.linalg.solve(R, y), [1, 2])
    assert 30 - 400/60 == pytest.approx(70/3) == 10 + 40*20/60           # serie en paralelo con el tirante


def test_cholesky_simbolico():
    a, b1, b2, t, y1, y2, c11, c12, c22 = sp.symbols("a b1 b2 t y1 y2 c11 c12 c22", real=True)
    b, y, C = sp.Matrix([b1, b2]), sp.Matrix([y1, y2]), sp.Matrix([[c11, c12], [c12, c22]])
    A = sp.Matrix(sp.BlockMatrix([[sp.Matrix([[a]]), b.T], [b, C]]))
    x = sp.Matrix([-(b.T*y)[0]/a, y1, y2])
    assert sp.simplify((x.T*A*x)[0] - (y.T*(C - b*b.T/a)*y)[0]) == 0


def test_conductor_refuerzo_y_familia_de_fuerzas():
    u0, _, s0 = resolver(3, COND[:2], {2: 20, 3: 40}, {1: 0})
    assert np.allclose(u0, [0, 1.5, 3.5]) and np.allclose(s0, [60, 40])
    assert 20*1.5 + 40*3.5 == 170 and 20*1 + 40*2 == 100
    assert 10*3.5/(1 + 10*(1/40 + 1/20)) == pytest.approx(20)
    Bl = compatibilidad(3, COND)[:, 1:]
    for x in (0, 20, 35):
        assert np.allclose(Bl.T @ [60 - x, 40 - x, x], [20, 40])
    assert diagnostico(3, COND, {1: 0}) == {"hiperestaticidad": 1, "mecanismos": 0}
    assert diagnostico(3, COND[:2], {1: 0}) == {"hiperestaticidad": 0, "mecanismos": 0}
    assert diagnostico(3, [(1, 2, 40.), (1, 2, 20.)], {1: 0}) == {"hiperestaticidad": 1, "mecanismos": 1}


def test_constantes_y_limites():
    assert np.hypot(4010, 3000) - 5000 == pytest.approx(8.0036, abs=1e-4)
    a, h, D = sp.symbols("a h Delta", positive=True); L = sp.sqrt(a**2 + h**2)
    serie = sp.series(sp.sqrt((a + D)**2 + h**2), D, 0, 3).removeO()
    assert sp.simplify(serie - L - D*a/L - D**2*h**2/L**2/(2*L)) == 0
    assert 6000/(80000*4) == pytest.approx(0.01875) and 1/(1 - 0.01875) == pytest.approx(1.019, abs=5e-4)
    # arriostre de cable en el pórtico del ejemplo: 27.8 kN/mm en un sentido, 15 en el otro
    assert 60/27.8 == pytest.approx(2.158, abs=1e-3) and 60/15 == 4
