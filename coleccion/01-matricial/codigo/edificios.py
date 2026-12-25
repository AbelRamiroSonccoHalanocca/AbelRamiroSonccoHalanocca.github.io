"""edificios.py: genera pórticos regulares de varios pisos y vanos para portico.py."""
import numpy as np
from portico import Portico


def marco(alturas, luces, EAc, EIc, EAv, EIv, w=0, F=None, bases="empotradas", **op):
    """Nudos numerados de izquierda a derecha y de abajo arriba.

    Barras: primero todas las columnas, piso a piso; después todas las vigas.
    w: carga vertical en cada viga. F: fuerza lateral en cada piso, en el eje izquierdo.
    """
    y, x = np.r_[0, np.cumsum(alturas)], np.r_[0, np.cumsum(luces)]
    p, c = len(alturas), len(x)
    nudo = lambda piso, eje: piso*c + eje + 1
    cols = [(nudo(i, j), nudo(i + 1, j)) for i in range(p) for j in range(c)]
    vigas = [(nudo(i, j), nudo(i, j + 1)) for i in range(1, p + 1) for j in range(c - 1)]
    n, m = len(cols), len(vigas)
    apoyos = {(j + 1, d): 0 for j in range(c) for d in range(3 if bases == "empotradas" else 2)}
    return Portico([(a, b) for b in y for a in x], cols + vigas,
                   [EAc]*n + [EAv]*m, [EIc]*n + [EIv]*m, apoyos,
                   {n + k + 1: [("h", w)] for k in range(m)} if w else {},
                   {(nudo(i + 1, 0), 0): f for i, f in enumerate(F or [])}, **op)
