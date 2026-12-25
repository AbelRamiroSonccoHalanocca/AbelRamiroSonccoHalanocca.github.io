"""energia.py: carga unitaria y método de Ritz en vigas. Unidades coherentes (kN, m)."""
import numpy as np
from numpy.polynomial import Polynomial


def integrar(f, a, b, tramos=8, puntos=6):
    """Cuadratura de Gauss compuesta de una función vectorizada f(x) en [a, b]."""
    t, p = np.polynomial.legendre.leggauss(puntos)
    bordes = np.linspace(a, b, tramos + 1)
    h = np.diff(bordes)/2
    x = (bordes[:-1] + bordes[1:])[:, None]/2 + h[:, None]*t
    return float(np.sum(h[:, None]*p*f(x)))


def carga_unitaria(M, M1, EI, a, b):
    """Desplazamiento por flexión: integral de M1 M / EI. Los tres son funciones de x."""
    return integrar(lambda x: M1(x)*M(x)/EI(x), a, b)


def ritz(formas, EI, L, q=lambda x: 0*x, puntuales=()):
    """Coeficientes de Ritz de una viga de luz L.

    formas: polinomios que cumplen las condiciones esenciales; q: carga distribuida;
    puntuales: pares (x, P). q y P son positivas en el sentido de v.
    Devuelve los coeficientes y el desplazamiento v como polinomio.
    """
    d2 = [f.deriv(2) for f in formas]
    K = np.array([[integrar(lambda x: EI(x)*a(x)*b(x), 0, L) for b in d2] for a in d2])
    f = np.array([integrar(lambda x: q(x)*g(x), 0, L) + sum(P*g(xp) for xp, P in puntuales)
                  for g in formas])
    c = np.linalg.solve(K, f)
    return c, sum((ci*g for ci, g in zip(c, formas)), Polynomial([0.0]))
