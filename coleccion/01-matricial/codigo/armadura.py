"""armadura.py: rigidez directa de armaduras planas y espaciales.

La misma rutina sirve en 2 y en 3 dimensiones: la dimensión se lee de las
coordenadas. Los nudos se numeran desde 1. Unidades coherentes (kN y mm).
"""
import numpy as np


def rigidez_barra(xi, xj, EA):
    """Rigidez en ejes globales, dirección n y longitud de una barra."""
    v = np.subtract(xj, xi).astype(float)
    L = np.linalg.norm(v)
    n = v/L
    N = EA/L*np.outer(n, n)
    return np.block([[N, -N], [-N, N]]), n, L


def destinos(i, j, g):
    """Grados de libertad globales de los nudos i y j, con g por nudo."""
    return [g*(a - 1) + d for a in (i, j) for d in range(g)]


def ensamblar(xyz, barras, EA):
    """Suma cada matriz de barra en las filas y columnas que indica destinos."""
    xyz = np.asarray(xyz, float)
    g = xyz.shape[1]
    K = np.zeros((xyz.size, xyz.size))
    for (i, j), ea in zip(barras, EA):
        q = destinos(i, j, g)
        K[np.ix_(q, q)] += rigidez_barra(xyz[i - 1], xyz[j - 1], ea)[0]
    return K


def mecanismos(Kll, tol=1e-9):
    """Movimientos sin rigidez: vectores propios de valor propio casi nulo."""
    lam, V = np.linalg.eigh(Kll)
    return V[:, lam < tol*lam[-1]]


def resolver(xyz, barras, EA, cargas, apoyos, d0=None):
    """cargas: {(nudo, dirección): fuerza}; apoyos: {(nudo, dirección): movimiento}.

    Direcciones 0, 1 y 2 para x, y, z. d0: alargamientos impuestos por barra.
    Devuelve u y reacciones, con una fila por nudo, y las fuerzas de barra s.
    """
    xyz = np.asarray(xyz, float)
    g, K = xyz.shape[1], ensamblar(xyz, barras, EA)
    d0 = np.zeros(len(barras)) if d0 is None else np.asarray(d0, float)
    f, u = np.zeros(xyz.size), np.zeros(xyz.size)
    for (a, d), valor in cargas.items():
        f[g*(a - 1) + d] += valor
    geo = [rigidez_barra(xyz[i - 1], xyz[j - 1], ea) for (i, j), ea in zip(barras, EA)]
    feq = np.zeros(xyz.size)                       # cargas equivalentes a d0
    for (i, j), ea, d, (_, n, L) in zip(barras, EA, d0, geo):
        feq[destinos(i, j, g)] += ea/L*d*np.r_[-n, n]
    r = np.array([g*(a - 1) + d for a, d in apoyos], int)
    u[r] = list(apoyos.values())
    l = np.setdiff1d(np.arange(xyz.size), r)
    Kll = K[np.ix_(l, l)]
    m = mecanismos(Kll).shape[1]
    if m:
        raise ValueError(f"estructura inestable: {m} mecanismo(s)")
    u[l] = np.linalg.solve(Kll, (f + feq)[l] - K[np.ix_(l, r)] @ u[r])
    reac = np.zeros(xyz.size)
    reac[r] = K[r] @ u - f[r] - feq[r]
    s = np.array([ea/L*(n @ (u[g*(j-1):g*j] - u[g*(i-1):g*i]) - d)
                  for (i, j), ea, d, (_, n, L) in zip(barras, EA, d0, geo)])
    return u.reshape(-1, g), reac.reshape(-1, g), s
