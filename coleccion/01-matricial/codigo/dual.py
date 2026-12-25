"""dual.py: métodos de rigidez y de flexibilidad a partir de la misma matriz B.

B: compatibilidad de los grados de libertad libres (una fila por deformación).
C: flexibilidad de los elementos, cuadrada (diagonal o por bloques).
f: cargas; d0: deformaciones impuestas (temperatura, montaje, asentamientos).
"""
import numpy as np


def armadura_plana(xy, barras, libres):
    """Matriz B de una armadura plana y longitudes de las barras.

    xy: coordenadas de los nudos; barras: pares (i, j) con nudos desde 1;
    libres: pares (nudo, dirección), con dirección 0 para x y 1 para y.
    """
    xy = np.asarray(xy, float)
    B, L = np.zeros((len(barras), 2*len(xy))), []
    for e, (i, j) in enumerate(barras):
        v = xy[j - 1] - xy[i - 1]
        L.append(np.hypot(*v))
        B[e, 2*j - 2:2*j] = v/L[-1]
        B[e, 2*i - 2:2*i] = -v/L[-1]
    return B[:, [2*(n - 1) + d for n, d in libres]], np.array(L)


def rigidez(B, C, f, d0=0):
    """Incógnitas: desplazamientos. Devuelve u y s."""
    S = np.linalg.inv(C)
    d0 = d0 + np.zeros(len(B))
    u = np.linalg.solve(B.T @ S @ B, f + B.T @ S @ d0)
    return u, S @ (B @ u - d0)


def base_estatica(B, redundantes):
    """Matrices G0 y G tales que s = G0 f + G x equilibra f para todo x."""
    m, n = B.shape
    p = [e for e in range(m) if e not in redundantes]
    inv = np.linalg.inv(B[p].T)          # falla si la estructura primaria es inestable
    G0, G = np.zeros((m, n)), np.zeros((m, m - n))
    G0[p] = inv
    G[p] = -inv @ B[redundantes].T
    G[redundantes] = np.eye(m - n)
    return G0, G


def flexibilidad(B, C, f, redundantes, d0=0):
    """Incógnitas: fuerzas redundantes. Devuelve x, s y u."""
    d0 = d0 + np.zeros(len(B))
    G0, G = base_estatica(B, redundantes)
    x = np.linalg.solve(G.T @ C @ G, -G.T @ (C @ G0 @ f + d0))
    s = G0 @ f + G @ x
    return x, s, G0.T @ (C @ s + d0)


def redundancia(B, C):
    """Matriz I - B K^-1 B' S. Su diagonal reparte el grado de hiperestaticidad."""
    S = np.linalg.inv(C)
    return np.eye(len(B)) - B @ np.linalg.solve(B.T @ S @ B, B.T @ S)


def viga_continua(luces, EI, w, asiento):
    """Viga continua con apoyos simples. Incógnitas de rigidez: giros en los apoyos.

    Deformaciones de cada tramo: giros de sus extremos respecto de la cuerda.
    w: carga hacia abajo por tramo; asiento: desplazamiento vertical (+ arriba) por apoyo.
    Devuelve B, C y las deformaciones impuestas d0.
    """
    n = len(luces)
    B, C, d0 = np.zeros((2*n, n + 1)), np.zeros((2*n, 2*n)), np.zeros(2*n)
    for i, L in enumerate(luces):
        g = slice(2*i, 2*i + 2)
        B[g, i:i + 2] = np.eye(2)
        C[g, g] = L/(6*EI)*np.array([[2, -1], [-1, 2]])
        cuerda = (asiento[i + 1] - asiento[i])/L
        d0[g] = w[i]*L**3/(24*EI)*np.array([-1, 1]) + cuerda
    return B, C, d0


def vigas_continuas_condicion(n):
    """Número de condición con n tramos iguales: reacciones, momentos y giros."""
    X = np.arange(1, n)/n
    a, b = np.minimum.outer(X, X), 1 - np.maximum.outer(X, X)
    Fr = a*b*(1 - a**2 - b**2)                     # viga simple de luz total, sin 1/(6EIL)
    B, C, _ = viga_continua([1.0]*n, 1.0, [0]*n, [0]*(n + 1))
    G = np.zeros((2*n, n - 1))
    for i in range(n - 1):
        G[2*i + 1, i], G[2*i + 2, i] = 1, -1
    return (np.linalg.cond(Fr), np.linalg.cond(G.T @ C @ G),
            np.linalg.cond(B.T @ np.linalg.inv(C) @ B))
