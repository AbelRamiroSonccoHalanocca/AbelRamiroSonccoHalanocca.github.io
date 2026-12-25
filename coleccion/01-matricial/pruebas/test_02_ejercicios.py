"""Capítulo 2: respuestas de los ejercicios (los de tabla están en test_02_teoria)."""
import numpy as np
import pytest
import sympy as sp
from numpy.polynomial import Polynomial
from energia import carga_unitaria, ritz

ap = pytest.approx
x, L, EI, w, P, R, a, k, d, c = sp.symbols("x L EI w P R a k d c", positive=True)
Q, I = sp.Rational, sp.integrate
cero = lambda e: sp.simplify(e) == 0


def test_voladizo_y_puntual():
    v = w/(24*EI)*(x**4 - 4*L*x**3 + 6*L**2*x**2)
    assert cero(v.subs(x, L) - w*L**4/8/EI) and cero(sp.diff(v, x).subs(x, L) - w*L**3/6/EI)
    assert cero(sp.diff(v, x, 2).subs(x, L)) and cero(EI*sp.diff(v, x, 4) - w)
    b = L - a
    U = (I((P*b*x/L)**2, (x, 0, a)) + I((P*a*x/L)**2, (x, 0, b)))/2/EI
    assert cero(sp.diff(U, P) - P*a**2*b**2/(3*EI*L))


def test_tirante_giro_temperatura():
    n = 1e3*(4/3*80*4/320000 + 5/3*100*5/400000)
    assert n == ap(3.42, abs=.005) and 1 - n/4.75 == ap(.28, abs=.005)
    assert 20*2.5**2/8e4 + 20*2.5*4/4e4 == ap(.00656, abs=5e-6)
    assert 1e-5*20/.5*4**2/2 == ap(3.2e-3)


def test_resorte_influencia():
    # descenso del extremo = R/k
    r = sp.solve(sp.Eq(w*L**4/8/EI - R*L**3/3/EI, R/k), R)[0]
    assert cero(r - 3*w*L/8/(1 + 3*EI/(k*L**3)))
    g = x**2*(3*L - x)/(6*EI)
    assert cero(EI*sp.diff(g, x, 2) - (L - x))
    r = P*g.subs(x, a)/g.subs(x, L)
    assert cero(r - P*a**2*(3*L - a)/(2*L**3)) and cero(I(r.subs(P, w), (a, 0, L)) - 3*w*L/8)


def test_cubico():
    s = sp.symbols("s", positive=True); D = (s/c)**Q(1, 3)
    U, Uc = c*D**4/4, 3*c*D**4/4
    assert cero(sp.diff(Uc, s) - D) and cero(sp.diff(U, s) - D/3)


def test_ritz_una_funcion():
    f = x**2*(L - x)
    A = I(w*f, (x, 0, L))/I(sp.expand(EI*sp.diff(f, x, 2)**2), (x, 0, L))
    assert cero(A - w*L/48/EI) and cero((A*f).subs(x, L/2) - w*L**4/384/EI)
    M = Q(3, 8)*w*L*x - w*x**2/2
    assert cero(I(A*w*f, (x, 0, L))/(I(sp.expand(M**2), (x, 0, L))/EI) - Q(5, 9))


def test_muro():
    r = np.sqrt(.75)          # flexión/corte = (H/lw)²/0.75
    assert r == ap(.866, abs=5e-4) and np.sqrt(.75*19) == ap(3.77, abs=.006)
    lw, H, E, G = 3., 3*r, 2.5, 1.
    assert H**3/(3*E*lw**3/12) == ap(H/(G*5/6*lw))


def test_continua():
    r = sp.solve(5*w*(2*L)**4/384/EI - R*(2*L)**3/48/EI - d, R)[0]
    M = w*(2*L)**2/8 - r*2*L/4
    assert cero(r - 5*w*L/4 + 6*EI*d/L**3) and cero(M + w*L**2/8 - 3*EI*d/L**2)
    assert cero(M.subs(d, w*L**4/24/EI)) and cero(r.subs(d, w*L**4/24/EI) - w*L)


def test_programa():
    l = 6.; E = lambda s: 25e6*.4*(1 - .5*(s/l)**2)**3/12
    M = lambda s: -50*(l - s) - 15*(l - s)**2
    assert 1e3*carga_unitaria(M, lambda s: -(l - s), E, 0, l) == ap(11.85, abs=.005)
    for n, esp in ((1, 11.276), (2, 11.833), (3, 11.827)):
        v = ritz([Polynomial([0]*(j + 2) + [l**-(j + 2)]) for j in range(n)], E, l,
                 lambda s: 30 + 0*s, [(l, 50.)])[1]
        assert 1e3*v(l) == ap(esp, abs=6e-4)


def test_soluciones_detalladas():
    L_, w_, E_, x_, a_, b_, P_ = sp.symbols("L w EI x a b P", positive=True)
    f = x_**2*(L_ - x_)
    K = E_*sp.integrate(f.diff(x_, 2)**2, (x_, 0, L_)); q = w_*sp.integrate(f, (x_, 0, L_))
    assert sp.simplify(K - 4*E_*L_**3) == 0 and sp.simplify(q/K - w_*L_/(48*E_)) == 0
    U = (sp.integrate((P_*b_*x_/(a_ + b_))**2, (x_, 0, a_)) + sp.integrate((P_*a_*x_/(a_ + b_))**2, (x_, 0, b_)))/(2*E_)
    assert sp.simplify(U.diff(P_) - P_*a_**2*b_**2/(3*E_*(a_ + b_))) == 0
    assert .5*4e-4*16 == pytest.approx(3.2e-3)
