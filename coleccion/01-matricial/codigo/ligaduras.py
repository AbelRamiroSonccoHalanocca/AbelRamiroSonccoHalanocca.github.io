"""ligaduras.py: condiciones lineales D u = c, acciones indirectas y asentamientos.

K y f son los de la estructura con sus apoyos fijos ya retirados, o completos si
los apoyos se incluyen en D. mu > 0: la ligadura tira en contra del sentido de D.
"""
import numpy as np
from scipy.linalg import qr


def solucion_general(D, c):
    """A y uc tales que u = A q + uc recorre todas las soluciones de D u = c."""
    D = np.atleast_2d(D).astype(float)
    m, n = D.shape
    *_, p = qr(D, pivoting=True)
    d, i = p[:m], np.sort(p[m:])                     # dependientes e independientes
    A, uc = np.zeros((n, n - m)), np.zeros(n)
    A[i, range(n - m)] = 1
    A[d] = -np.linalg.solve(D[:, d], D[:, i])
    uc[d] = np.linalg.solve(D[:, d], np.atleast_1d(c))
    return A, uc


def transformar(K, f, D, c):
    """Reduce las incógnitas. Devuelve u y las fuerzas de ligadura K u - f."""
    A, uc = solucion_general(D, c)
    u = uc + A @ np.linalg.solve(A.T @ K @ A, A.T @ (f - K @ uc))
    return u, K @ u - f


def multiplicadores(K, f, D, c):
    """Amplía el sistema. Devuelve u y los multiplicadores mu."""
    D = np.atleast_2d(D)
    m, n = D.shape
    M = np.block([[K, D.T], [D, np.zeros((m, m))]])
    x = np.linalg.solve(M, np.r_[f, np.atleast_1d(c)])
    return x[:n], x[n:]


def penalizar(K, f, D, c, eta):
    """Sustituye cada ligadura por un resorte de rigidez eta."""
    D, c = np.atleast_2d(D), np.atleast_1d(c)
    u = np.linalg.solve(K + eta*D.T @ D, f + eta*D.T @ c)
    return u, eta*(D @ u - c)


def rigidez_apoyos(K, r):
    """Matriz K* de asentamientos: reacciones = K* por movimientos de los apoyos r."""
    l = np.setdiff1d(np.arange(len(K)), r)
    return K[np.ix_(r, r)] - K[np.ix_(r, l)] @ np.linalg.solve(K[np.ix_(l, l)], K[np.ix_(l, r)])


def perfil_termico(capas, T, quiebros=(), alfa=1e-5, E=30e6):
    """Descompone una temperatura T(y); y se mide desde la cara inferior, en m.

    capas: lista de (y inferior, y superior, ancho). quiebros: puntos donde T cambia
    de expresión. Devuelve un diccionario con A, yc, I, e0, k0 y la función residuo(y).
    """
    t, p = np.polynomial.legendre.leggauss(6)
    y, dA = [], []
    for a, b, ancho in capas:
        cortes = sorted({a, b, *(q for q in quiebros if a < q < b)})
        for y0, y1 in zip(cortes[:-1], cortes[1:]):
            y.append(y0 + (1 + t)*(y1 - y0)/2)
            dA.append(p*(y1 - y0)/2*ancho)
    y, dA = np.concatenate(y), np.concatenate(dA)
    A = dA.sum()
    yc = dA @ y/A
    I = dA @ (y - yc)**2
    aT = alfa*np.vectorize(T, otypes=[float])(y)
    e0, k0 = dA @ aT/A, -dA @ (aT*(y - yc))/I
    return dict(A=A, yc=yc, I=I, e0=e0, k0=k0,
                residuo=lambda s: E*(e0 - k0*(np.asarray(s) - yc) - alfa*np.vectorize(T, otypes=[float])(s)))
