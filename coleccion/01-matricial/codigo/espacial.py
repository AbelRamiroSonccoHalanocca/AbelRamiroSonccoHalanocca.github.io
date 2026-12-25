"""espacial.py: rigidez directa de pórticos espaciales y parrillas.

Nudos y barras numerados desde 1. Seis movimientos por nudo, en este orden:
ux, uy, uz, giro x, giro y, giro z (0 a 5). El eje global z es vertical.
Cargas de una barra, en una lista de tuplas (unidades: kN y m):
  ("g", gx, gy, gz)     uniforme en ejes globales, por metro de barra
  ("P", Px, Py, Pz, a)  puntual en ejes globales, a distancia a del nudo 1
  ("t", mt)             momento torsor uniforme
"""
import numpy as np
from viga import hermite, rigidez_viga

# Posición de v1, giro1, v2, giro2 de cada flexión, y su signo respecto de la viga
FLEXION_Z, FLEXION_Y = [1, 5, 7, 11], [2, 4, 8, 10]
SIGNO_Y = np.array([1, -1, 1, -1])                    # giro y = -(pendiente)


def rigidez_local(EA, GJ, EIy, EIz, L):
    """Matriz de 12 x 12 en los ejes principales de la barra."""
    k, par = np.zeros((12, 12)), np.array([[1, -1], [-1, 1]])
    k[np.ix_([0, 6], [0, 6])] = EA/L*par
    k[np.ix_([3, 9], [3, 9])] = GJ/L*par
    k[np.ix_(FLEXION_Z, FLEXION_Z)] = rigidez_viga(EIz, L)
    k[np.ix_(FLEXION_Y, FLEXION_Y)] = rigidez_viga(EIy, L)*np.outer(SIGNO_Y, SIGNO_Y)
    return k


def rigidez_parrilla(EI, GJ, L):
    """Orden: uz1, giro x1, giro y1, uz2, giro x2, giro y2 (locales)."""
    q = [2, 3, 4, 8, 9, 10]
    return rigidez_local(0, GJ, EI, 0, L)[np.ix_(q, q)]


def ejes(xi, xj, ref=None, gamma=0):
    """Matriz R (filas: ejes locales) y longitud. gamma, en grados.

    ref: vector del plano local x-z, del lado +z. Por defecto, la vertical;
    en barras verticales, el eje global x.
    """
    d = np.subtract(xj, xi).astype(float)
    L = np.linalg.norm(d)
    n = d/L
    if ref is None:
        ref = [0, 0, 1] if np.hypot(n[0], n[1]) > 1e-6 else [1, 0, 0]
    y = np.cross(ref, n)
    if np.linalg.norm(y) < 1e-9*np.linalg.norm(ref):
        raise ValueError("el vector de referencia es paralelo a la barra")
    y /= np.linalg.norm(y)
    z = np.cross(n, y)
    c, s = np.cos(np.radians(gamma)), np.sin(np.radians(gamma))
    return np.array([n, c*y + s*z, -s*y + c*z]), L


def equivalentes(cargas, R, L):
    """Fuerzas nodales equivalentes en ejes locales."""
    f = np.zeros(12)
    for tipo, *d in cargas:
        if tipo == "t":
            f[[3, 9]] += d[0]*L/2
            continue
        p = R @ d[:3]
        if tipo == "g":
            axial, h = np.array([L/2, L/2]), np.array([L/2, L*L/12, L/2, -L*L/12])
        else:
            axial, h = np.array([1 - d[3]/L, d[3]/L]), hermite(d[3], L)
        f[[0, 6]] += p[0]*axial
        f[FLEXION_Z] += p[1]*h
        f[FLEXION_Y] += p[2]*h*SIGNO_Y
    return f


class Espacial:
    """secciones: una tupla (EA, GJ, EIy, EIz) por barra, o una para todas.

    apoyos y resortes: {(nudo, 0 a 5): valor}; nodales: {(nudo, 0 a 5): fuerza}.
    ref y gamma: {barra: valor}. diafragmas: lista de (nudos, (x0, y0), (Fx, Fy, Mz)).
    """
    def __init__(self, xyz, barras, secciones, apoyos, cargas={}, nodales={},
                 resortes={}, ref={}, gamma={}, diafragmas=()):
        self.xyz, self.barras, n = np.asarray(xyz, float), barras, len(xyz)
        if np.ndim(secciones) == 1:
            secciones = [secciones]*len(barras)
        N = 6*n
        self.K, f, self.partes = np.zeros((N, N)), np.zeros(N), []
        for e, (i, j) in enumerate(barras, 1):
            R, L = ejes(self.xyz[i - 1], self.xyz[j - 1], ref.get(e), gamma.get(e, 0))
            T = np.kron(np.eye(4), R)                 # cuatro bloques R
            t = [6*(a - 1) + d for a in (i, j) for d in range(6)]
            kl, q = rigidez_local(*secciones[e - 1], L), cargas.get(e, [])
            fl = equivalentes(q, R, L)
            self.K[np.ix_(t, t)] += T.T @ kl @ T
            f[t] += T.T @ fl
            self.partes.append((R, L, T, t, kl, fl, q))
        for (a, d), valor in nodales.items():
            f[6*(a - 1) + d] += valor
        for (a, d), valor in resortes.items():
            self.K[6*(a - 1) + d, 6*(a - 1) + d] += valor
        r = [6*(a - 1) + d for a, d in apoyos]
        self.u = np.zeros(N)
        self.u[r] = list(apoyos.values())
        Z, g = np.eye(N), []                          # u = Z q, con las ligaduras
        for nudos, (x0, y0), F in diafragmas:
            G = np.zeros((N, 3))                      # traslaciones y giro del piso
            for a in nudos:
                x, y = self.xyz[a - 1, :2] - (x0, y0)
                G[[6*a - 6, 6*a - 5, 6*a - 1]] = [[1, 0, -y], [0, 1, x], [0, 0, 1]]
            r = r + [6*(a - 1) + d for a in nudos for d in (0, 1, 5)]
            Z, g = np.hstack([Z, G]), g + list(F)
        Z = np.delete(Z, r, axis=1)
        g = np.r_[np.zeros(Z.shape[1] - len(g)), g]
        self.Kll = Z.T @ self.K @ Z
        d = np.sqrt(np.diag(self.Kll).clip(1e-12))     # escala: diagonal unitaria
        if np.linalg.cond(self.Kll/np.outer(d, d)) > 1e11:
            raise ValueError("estructura inestable")
        self.q = np.linalg.solve(self.Kll, Z.T @ (f - self.K @ self.u) + g)
        self.pisos = self.q[len(self.q) - 3*len(diafragmas):].reshape(-1, 3)
        self.u = self.u + Z @ self.q
        reac = self.K @ self.u - f
        self.reacciones = {a: reac[6*(a[0] - 1) + a[1]] for a in apoyos}
        self.u = self.u.reshape(-1, 6)

    def extremos(self, e):
        """Las doce fuerzas locales de los extremos de la barra e."""
        R, L, T, t, kl, fl, q = self.partes[e - 1]
        return kl @ T @ self.u.ravel()[t] - fl

    def esfuerzos(self, e, s):
        """N, Vy, Vz, Mt, My, Mz a distancia s (un número) del nudo 1."""
        R, L, *_, q = self.partes[e - 1]
        f = self.extremos(e)
        F, M = f[:3].copy(), -f[3:6] + s*np.array([0, -f[2], f[1]])
        for tipo, *d in q:
            if tipo == "t":
                M[0] -= d[0]*s
                continue
            p, a = R @ d[:3], s/2
            if tipo == "g":
                p = p*s
            else:
                p, a = p*(s >= d[3]), s - d[3]
            F += p
            M += a*np.array([0, -p[2], p[1]])
        return np.r_[-F[0], F[1:], M]


def parrilla(xy, barras, EI, GJ, apoyos, cargas={}, nodales={}, **op):
    """Parrilla en el plano xy. Movimientos por nudo: uz, giro x, giro y (0, 1, 2).

    cargas: {barra: w hacia abajo}. Devuelve un Espacial con ux, uy y giro z fijos.
    """
    m = len(barras)
    EI, GJ = np.broadcast_to(EI, m), np.broadcast_to(GJ, m)
    ap = {(a, d + 2): v for (a, d), v in apoyos.items()}
    ap.update({(a, d): 0 for a in range(1, len(xy) + 1) for d in (0, 1, 5)})
    return Espacial([(x, y, 0) for x, y in xy], barras,
                    [(1, g, e, 1) for e, g in zip(EI, GJ)], ap,
                    {e: [("g", 0, 0, -w)] for e, w in cargas.items()},
                    {(a, d + 2): v for (a, d), v in nodales.items()}, **op)
