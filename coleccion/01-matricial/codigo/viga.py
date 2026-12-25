"""viga.py: rigidez directa de vigas rectas de Euler-Bernoulli.

Nudos numerados desde 1, sobre un eje horizontal. Unidades: kN y m.
Cargas de un elemento (positivas hacia arriba), en una lista de tuplas:
  ("q", q1, q2)  repartida lineal, de q1 a q2      ("P", P, a)  puntual a distancia a
  ("k", kappa0)  curvatura impuesta por temperatura
"""
import numpy as np


def rigidez_viga(EI, L):
    """Orden de los movimientos: v1, giro1, v2, giro2."""
    return EI/L**3*np.array([[12, 6*L, -12, 6*L], [6*L, 4*L*L, -6*L, 2*L*L],
                             [-12, -6*L, 12, -6*L], [6*L, 2*L*L, -6*L, 4*L*L]])


def hermite(x, L):
    """Las cuatro funciones de forma en x."""
    r = x/L
    return np.array([1 - 3*r**2 + 2*r**3, x*(1 - r)**2, 3*r**2 - 2*r**3, x*r*(r - 1)])


def equivalentes(cargas, EI, L):
    """Fuerzas nodales equivalentes: opuestas a las de empotramiento."""
    f = np.zeros(4)
    for tipo, *c in cargas:
        if tipo == "q":
            a, b = c
            f += L/60*np.array([21*a + 9*b, L*(3*a + 2*b), 9*a + 21*b, -L*(2*a + 3*b)])
        elif tipo == "P":
            f += c[0]*hermite(c[1], L)
        else:
            f += EI*c[0]*np.array([0, -1, 0, 1])
    return f


class Viga:
    """x: abscisas de los nudos; EI y cargas: una entrada por elemento.

    apoyos y resortes: {(nudo, 0 ó 1): valor}, con 0 = v y 1 = giro.
    nodales: {(nudo, 0 ó 1): fuerza o momento}. rotulas: nudos con dos giros.
    """
    def __init__(self, x, EI, apoyos, cargas=None, nodales={}, resortes={}, rotulas=()):
        self.x, self.EI, n = np.asarray(x, float), EI, len(x)
        self.L, m = np.diff(self.x), n - 1
        self.cargas = cargas or [[]]*m
        extra = {a: 2*n + i for i, a in enumerate(rotulas)}     # giro a la derecha
        self.destinos = [[2*e, extra.get(e + 1, 2*e + 1), 2*e + 2, 2*e + 3] for e in range(m)]
        N = 2*n + len(extra)
        self.K, f = np.zeros((N, N)), np.zeros(N)
        for e, t in enumerate(self.destinos):
            self.K[np.ix_(t, t)] += rigidez_viga(EI[e], self.L[e])
            f[t] += equivalentes(self.cargas[e], EI[e], self.L[e])
        for (a, d), valor in nodales.items():
            f[2*(a - 1) + d] += valor
        for (a, d), valor in resortes.items():
            self.K[2*(a - 1) + d, 2*(a - 1) + d] += valor
        r = [2*(a - 1) + d for a, d in apoyos]
        self.l = np.setdiff1d(np.arange(N), r)
        self.u = np.zeros(N)
        self.u[r] = list(apoyos.values())
        self.Kll = self.K[np.ix_(self.l, self.l)]
        self.fl = (f - self.K @ self.u)[self.l]
        self.u[self.l] = np.linalg.solve(self.Kll, self.fl)
        reac = self.K @ self.u - f
        self.reacciones = {a: reac[i] for a, i in zip(apoyos, r)}

    def extremos(self, e):
        """Fuerzas en los extremos del elemento e (desde 0): f1, m1, f2, m2."""
        return (rigidez_viga(self.EI[e], self.L[e]) @ self.u[self.destinos[e]]
                - equivalentes(self.cargas[e], self.EI[e], self.L[e]))

    def esfuerzos(self, e, s):
        """V, M y v exactos a distancia s del extremo izquierdo del elemento e."""
        s, L, EI = np.asarray(s, float), self.L[e], self.EI[e]
        f1, m1 = self.extremos(e)[:2]
        v1, g1 = self.u[self.destinos[e][:2]]
        V, M, v = f1 + 0*s, f1*s - m1, v1 + g1*s + (f1*s**3/6 - m1*s**2/2)/EI
        for tipo, *c in self.cargas[e]:
            if tipo == "q":
                a, p = c[0], (c[1] - c[0])/L
                V, M = V + a*s + p*s**2/2, M + a*s**2/2 + p*s**3/6
                v = v + (a*s**4/24 + p*s**5/120)/EI
            elif tipo == "P":
                t = np.maximum(s - c[1], 0)
                V, M, v = V + c[0]*(s >= c[1]), M + c[0]*t, v + c[0]*t**3/6/EI
            else:
                v = v + c[0]*s**2/2
        return V, M, v
