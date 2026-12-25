"""matricial.py: análisis matricial de estructuras. Capítulo 1: sistemas de resortes.

Los nudos se numeran desde 1, como en el texto. Cada elemento es una terna (i, j, k).
Las unidades deben ser coherentes: por ejemplo, kN, mm y kN/mm.
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve

def rigidez_resorte(k):
    """Matriz de rigidez 2x2 de un resorte de constante k."""
    return k*np.array([[1.0, -1.0], [-1.0, 1.0]])

def ensamblar(n, elementos):
    """Rigidez de la estructura libre: suma cada k^e en las filas y columnas de sus nudos."""
    K = np.zeros((n, n))
    for i, j, k in elementos:
        g = [i - 1, j - 1]
        K[np.ix_(g, g)] += rigidez_resorte(k)
    return K

def compatibilidad(n, elementos):
    """Matriz B: la fila e da el alargamiento d_e = u_j - u_i."""
    B = np.zeros((len(elementos), n))
    for e, (i, j, _) in enumerate(elementos):
        B[e, i - 1], B[e, j - 1] = -1.0, 1.0
    return B

def separar(n, apoyos):
    """Índices de los grados de libertad libres y restringidos."""
    r = np.array(sorted(a - 1 for a in apoyos), dtype=int)
    return np.setdiff1d(np.arange(n), r), r

def resolver(n, elementos, cargas, apoyos):
    """Resuelve K u = f.

    cargas: {nudo: fuerza}; apoyos: {nudo: desplazamiento impuesto}.
    Devuelve desplazamientos u, reacciones (vector de n) y fuerzas s de los elementos.
    """
    K = ensamblar(n, elementos)
    f, u = np.zeros(n), np.zeros(n)
    for a, valor in cargas.items():
        f[a - 1] = valor
    for a, valor in apoyos.items():
        u[a - 1] = valor
    l, r = separar(n, apoyos)
    Kll = K[np.ix_(l, l)]
    if len(l):
        if np.linalg.eigvalsh(Kll)[0] < 1e-12*np.abs(Kll).max():
            raise ValueError("K_ll es singular: hay un mecanismo o faltan apoyos")
        u[l] = cho_solve(cho_factor(Kll), f[l] - K[np.ix_(l, r)] @ u[r])
    reacciones = np.zeros(n)
    reacciones[r] = K[r] @ u - f[r]
    s = np.array([k for *_, k in elementos])*(compatibilidad(n, elementos) @ u)
    return u, reacciones, s

def diagnostico(n, elementos, apoyos):
    """Grados de hiperestaticidad y de mecanismo a partir del rango de B_l."""
    l, _ = separar(n, apoyos)
    rango = np.linalg.matrix_rank(compatibilidad(n, elementos)[:, l])
    return {"hiperestaticidad": int(len(elementos) - rango),
            "mecanismos": int(len(l) - rango)}
