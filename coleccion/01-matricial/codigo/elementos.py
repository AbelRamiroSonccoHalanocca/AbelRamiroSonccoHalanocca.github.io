"""elementos.py: barras con corte, uniones flexibles, brazos rígidos, sección variable
y apoyo elástico. Unidades: kN y m. Orden de flexión: v1, giro1, v2, giro2.
"""
import numpy as np


def condensar(K, f, c):
    """Elimina los movimientos c: matriz y fuerzas de los restantes."""
    r = np.setdiff1d(np.arange(len(K)), c)
    X = np.linalg.solve(K[np.ix_(c, c)], np.c_[K[np.ix_(c, r)], f[c]])
    return K[np.ix_(r, r)] - K[np.ix_(r, c)] @ X[:, :-1], f[r] - K[np.ix_(r, c)] @ X[:, -1]


def flexibilidad(EI, L, GA=np.inf, giro=(np.inf, np.inf), n=6):
    """Matriz F de 2 x 2: giros respecto de la cuerda por momentos en los extremos.

    EI y GA: números o funciones de xi = x/L. giro: rigidez de las dos uniones.
    """
    t, p = np.polynomial.legendre.leggauss(n)
    xi, p = (1 + t)/2, p*L/2
    ei, ga = [f(xi) if callable(f) else np.full(n, float(f)) for f in (EI, GA)]
    M, V = np.array([xi - 1, xi]), np.full((2, n), 1/L)     # esfuerzos por momentos unitarios
    with np.errstate(divide="ignore"):
        return (M*p/ei) @ M.T + (V*p/ga) @ V.T + np.diag(1/np.array(giro, float))


def rigidez(F, L):
    """Matriz de 4 x 4 a partir de la flexibilidad."""
    A = np.array([[1/L, 1, -1/L, 0], [1/L, 0, -1/L, 1]])
    return A.T @ np.linalg.solve(F, A)


def timoshenko(EI, GA, L):
    P = 12*EI/(GA*L*L)
    return EI/L**3/(1 + P)*np.array([[12, 6*L, -12, 6*L], [6*L, (4 + P)*L*L, -6*L, (2 - P)*L*L],
                                     [-12, -6*L, 12, -6*L], [6*L, (2 - P)*L*L, -6*L, (4 + P)*L*L]])


def winkler(EI, kw, L):
    """Matriz exacta de la viga sobre apoyo elástico; kw en kN por m de viga y por m."""
    a = (kw/4/EI)**.25
    s, c, S, C = np.sin(a*L), np.cos(a*L), np.sinh(a*L), np.cosh(a*L)
    k = 2*EI*a/(S*S - s*s)
    b, g, d = 2*a*a*k*(C*S + c*s), a*k*(S*S + s*s), k*(C*S - c*s)
    b2, g2, d2 = 2*a*a*k*(C*s + S*c), 2*a*k*S*s, k*(C*s - S*c)
    return np.array([[b, g, -b2, g2], [g, d, -g2, d2], [-b2, -g2, b, -g], [g2, d2, -g, d]])


def brazos(c1, c2):
    """Movimientos de las caras a partir de los de los nudos."""
    return np.array([[1, c1, 0, 0], [0, 1, 0, 0], [0, 0, 1, -c2], [0, 0, 0, 1.]])


class Barra:
    """Barra general. q: carga transversal uniforme entre nudos (+ hacia +y local).

    P: lista de (fuerza, distancia a la cara 1). kw: apoyo elástico (con EI constante,
    sin corte, uniones flexibles ni cargas P).
    """
    def __init__(self, EA, EI, GA=np.inf, giro=(np.inf, np.inf), c=(0, 0), q=0, P=(), kw=0, n=6):
        self.EA, self.EI, self.GA, self.giro, self.c = EA, EI, GA, giro, c
        self.q, self.P, self.kw, self.n = q, P, kw, n

    def formar(self, largo):
        """Matriz y fuerzas equivalentes, de 6 y en ejes locales, referidas a los nudos."""
        c1, c2 = self.c
        L = self.L = largo - c1 - c2
        q, fr = self.q, np.zeros(4)
        if self.kw:
            k = winkler(self.EI, self.kw, L)
            fr = k @ np.array([q/self.kw, 0, q/self.kw, 0])
        else:
            F = flexibilidad(self.EI, L, self.GA, self.giro, self.n)
            k = rigidez(F, L)
            e0, R = np.zeros(2), np.array([q*L/2, 0, q*L/2, 0])
            t, p = np.polynomial.legendre.leggauss(self.n)
            tramos = np.r_[0, sorted(a for _, a in self.P), L]
            for x0, x1 in zip(tramos[:-1], tramos[1:]):           # M de la viga simple
                x, w = x0 + (1 + t)*(x1 - x0)/2, p*(x1 - x0)/2
                M = -q*x*(L - x)/2 - sum(f*np.where(x < a, x*(L - a), a*(L - x))/L for f, a in self.P)
                ei = self.EI(x/L) if callable(self.EI) else self.EI
                e0 += np.array([x/L - 1, x/L]) @ (M*w/ei)
            for f, a in self.P:
                R += f*np.array([1 - a/L, 0, a/L, 0])
            fr = rigidez_por_giros(F, L) @ e0 + R
        H = brazos(c1, c2)
        self.kf, self.ff, self.H = k, fr, H
        K, f = np.zeros((6, 6)), np.zeros(6)
        K[np.ix_([0, 3], [0, 3])] = self.EA/largo*np.array([[1, -1], [-1, 1]])
        K[np.ix_([1, 2, 4, 5], [1, 2, 4, 5])] = H.T @ k @ H
        f[[1, 2, 4, 5]] = H.T @ fr + q*np.array([c1, c1*c1/2, c2, -c2*c2/2])
        return K, f


def rigidez_por_giros(F, L):
    """Fuerzas nodales equivalentes por unidad de giro e0 de la viga simple."""
    return np.array([[1/L, 1/L], [1, 0], [-1/L, -1/L], [0, 1]]) @ np.linalg.inv(F)


class Marco:
    """xy: nudos; barras: lista de (i, j, Barra). Nudos y barras desde 1."""
    def __init__(self, xy, barras, apoyos, nodales={}, resortes={}):
        self.xy, N = np.asarray(xy, float), 3*len(xy)
        self.K, f, self.partes = np.zeros((N, N)), np.zeros(N), []
        for i, j, b in barras:
            d = self.xy[j - 1] - self.xy[i - 1]
            largo = np.hypot(*d); c, s = d/largo
            T = np.kron(np.eye(2), [[c, s, 0], [-s, c, 0], [0, 0, 1]])
            t = [3*(a - 1) + k for a in (i, j) for k in range(3)]
            k, fe = b.formar(largo)
            self.K[np.ix_(t, t)] += T.T @ k @ T
            f[t] += T.T @ fe
            self.partes.append((b, T, t, k, fe))
        for (a, d), v in nodales.items():
            f[3*(a - 1) + d] += v
        for (a, d), v in resortes.items():
            self.K[3*(a - 1) + d, 3*(a - 1) + d] += v
        r = [3*(a - 1) + d for a, d in apoyos]
        l = np.setdiff1d(np.arange(N), r)
        u = np.zeros(N); u[r] = list(apoyos.values())
        u[l] = np.linalg.solve(self.K[np.ix_(l, l)], (f - self.K @ u)[l])
        reac = self.K @ u - f
        self.u, self.reacciones = u.reshape(-1, 3), {a: reac[k] for a, k in zip(apoyos, r)}

    def nudos(self, e):
        """Fuerzas locales sobre la barra e en los nudos: fx1, fy1, m1, fx2, fy2, m2."""
        b, T, t, k, fe = self.partes[e - 1]
        return k @ T @ self.u.ravel()[t] - fe

    def caras(self, e):
        """Fuerzas en los extremos del tramo flexible: f1, m1, f2, m2."""
        b, T, t, *_ = self.partes[e - 1]
        return b.kf @ b.H @ (T @ self.u.ravel()[t])[[1, 2, 4, 5]] - b.ff
