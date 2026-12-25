"""portico.py: rigidez directa de pórticos planos de Euler-Bernoulli.

Nudos y barras numerados desde 1. Tres movimientos por nudo: u, v y giro.
Cargas de una barra, en una lista de tuplas (unidades: kN y m):
  ("q", q1, q2)  transversal, lineal, en ejes locales   ("P", P, a)  puntual transversal
  ("p", p)       axial uniforme, en ejes locales        ("k", k0)    curvatura impuesta
  ("e", e0)      alargamiento unitario impuesto
  ("g", gx, gy)  uniforme en ejes globales, por metro de barra
  ("h", w)       vertical hacia abajo, por metro de proyección horizontal
"""
import numpy as np
from viga import equivalentes as eq_viga, rigidez_viga

AXIAL, FLEXION = [0, 3], [1, 2, 4, 5]


def rigidez_local(EA, EI, L):
    """Orden: u1, v1, giro1, u2, v2, giro2, en ejes de la barra."""
    k = np.zeros((6, 6))
    k[np.ix_(AXIAL, AXIAL)] = EA/L*np.array([[1, -1], [-1, 1]])
    k[np.ix_(FLEXION, FLEXION)] = rigidez_viga(EI, L)
    return k


def transformacion(xi, xj):
    """Matriz T de ejes globales a locales, y longitud."""
    v = np.subtract(xj, xi).astype(float)
    L = np.hypot(*v)
    c, s = v/L
    R = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    return np.block([[R, np.zeros((3, 3))], [np.zeros((3, 3)), R]]), L


def a_locales(cargas, c, s):
    """Expresa las cargas globales como cargas axiales y transversales."""
    sal = []
    for tipo, *d in cargas:
        if tipo == "h":                         # por metro horizontal
            tipo, d = "g", (0, -d[0]*abs(c))
        if tipo == "g":
            gx, gy = d
            sal += [("p", c*gx + s*gy), ("q", -s*gx + c*gy, -s*gx + c*gy)]
        else:
            sal.append((tipo, *d))
    return sal


def equivalentes(cargas, EA, EI, L):
    """Fuerzas nodales equivalentes en ejes locales."""
    f = np.zeros(6)
    f[FLEXION] = eq_viga([x for x in cargas if x[0] in "qPk"], EI, L)
    for tipo, *d in cargas:
        if tipo == "p":
            f[AXIAL] += d[0]*L/2
        elif tipo == "e":
            f[AXIAL] += EA*d[0]*np.array([-1, 1])
    return f


class Portico:
    """apoyos y resortes: {(nudo, 0, 1 ó 2): valor}; nodales: {(nudo, dir): fuerza}.

    cargas: {barra: [tuplas]}. rotulas: lista de (barra, extremo 1 ó 2) que reciben
    un giro propio. inextensible=True suprime la deformación axial.
    """
    def __init__(self, xy, barras, EA, EI, apoyos, cargas={}, nodales={}, resortes={},
                 rotulas=(), inextensible=False):
        n, m = len(xy), len(barras)
        self.xy, self.barras = np.asarray(xy, float), barras
        self.EA, self.EI = np.broadcast_to(EA, m), np.broadcast_to(EI, m)
        self.T, self.L, self.cargas, self.destinos = [], [], [], []
        for e, (i, j) in enumerate(barras, 1):
            T, L = transformacion(self.xy[i - 1], self.xy[j - 1])
            self.T.append(T); self.L.append(L)
            self.cargas.append(a_locales(cargas.get(e, []), T[0, 0], T[0, 1]))
            self.destinos.append([3*(a - 1) + d for a in (i, j) for d in range(3)])
        for k, (e, extremo) in enumerate(rotulas):
            self.destinos[e - 1][3*extremo - 1] = 3*n + k
        N = 3*n + len(rotulas)
        self.K, f, Ba = np.zeros((N, N)), np.zeros(N), np.zeros((m, N))
        for e, t in enumerate(self.destinos):
            T, L, ea, ei = self.T[e], self.L[e], self.EA[e], self.EI[e]
            self.K[np.ix_(t, t)] += T.T @ rigidez_local(0 if inextensible else ea, ei, L) @ T
            f[t] += T.T @ equivalentes(self.cargas[e], ea, ei, L)
            Ba[e, t] += T[3] - T[0]                      # alargamiento
        for (a, d), valor in nodales.items():
            f[3*(a - 1) + d] += valor
        for (a, d), valor in resortes.items():
            self.K[3*(a - 1) + d, 3*(a - 1) + d] += valor
        r = [3*(a - 1) + d for a, d in apoyos]
        l = np.setdiff1d(np.arange(N), r)
        self.u, self.l, self.N_rig = np.zeros(N), l, None
        self.u[r] = list(apoyos.values())
        self.Kll = self.K[np.ix_(l, l)]
        fl = (f - self.K @ self.u)[l]
        if inextensible:                                 # Ba u = e0 L, con multiplicadores N
            e0L = np.array([L*sum(d[0] for t, *d in c if t == "e")
                            for c, L in zip(self.cargas, self.L)])
            f0 = [sum(self.EA[e]*d[0] for t, *d in c if t == "e") for e, c in enumerate(self.cargas)]
            fl = fl - Ba[:, l].T @ np.array(f0)
            A = np.block([[self.Kll, Ba[:, l].T], [Ba[:, l], np.zeros((m, m))]])
            x = np.linalg.lstsq(A, np.r_[fl, e0L - Ba @ self.u], rcond=1e-12)[0]
            self.u[l], self.N_rig = x[:len(l)], x[len(l):]
        else:
            if np.linalg.cond(self.Kll) > 1e13:
                raise ValueError("estructura inestable")
            self.u[l] = np.linalg.solve(self.Kll, fl)
        F = np.zeros(N)
        for e, t in enumerate(self.destinos):
            F[t] += self.T[e].T @ self.extremos(e + 1)
        for (a, d), valor in nodales.items():
            F[3*(a - 1) + d] -= valor
        self.reacciones = {a: F[i] for a, i in zip(apoyos, r)}

    def extremos(self, e):
        """Fuerzas locales en los extremos de la barra e: fx1, fy1, m1, fx2, fy2, m2."""
        e -= 1
        ue = self.T[e] @ self.u[self.destinos[e]]
        ea = self.EA[e] if self.N_rig is None else 0
        f = rigidez_local(ea, self.EI[e], self.L[e]) @ ue
        f -= equivalentes([c for c in self.cargas[e] if ea or c[0] != "e"],
                          ea, self.EI[e], self.L[e])
        if self.N_rig is not None:
            f[AXIAL] += self.N_rig[e]*np.array([-1, 1])
        return f

    def esfuerzos(self, e, s):
        """N, V, M y flecha local v a distancia s del primer extremo de la barra e."""
        f, s, EI = self.extremos(e), np.asarray(s, float), self.EI[e - 1]
        L, (_, v1, g1) = self.L[e - 1], (self.T[e - 1] @ self.u[self.destinos[e - 1]])[:3]
        N, V, M = -f[0] + 0*s, f[1] + 0*s, f[1]*s - f[2]
        v = v1 + g1*s + (f[1]*s**3/6 - f[2]*s**2/2)/EI
        for tipo, *d in self.cargas[e - 1]:
            if tipo == "p":
                N = N - d[0]*s
            elif tipo == "q":
                a, p = d[0], (d[1] - d[0])/L
                V, M = V + a*s + p*s**2/2, M + a*s**2/2 + p*s**3/6
                v = v + (a*s**4/24 + p*s**5/120)/EI
            elif tipo == "P":
                t = np.maximum(s - d[1], 0)
                V, M, v = V + d[0]*(s >= d[1]), M + d[0]*t, v + d[0]*t**3/6/EI
            elif tipo == "k":
                v = v + d[0]*s**2/2
        return N, V, M, v
