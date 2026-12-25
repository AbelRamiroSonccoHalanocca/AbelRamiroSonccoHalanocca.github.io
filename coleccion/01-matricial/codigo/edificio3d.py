"""edificio3d.py: edificio de planta rectangular de un vano por lado."""
import numpy as np
from espacial import Espacial

ESQUINAS = "ABCD"          # A(0,0), B(a,0), C(a,b), D(0,b)


def edificio(a, b, alturas, columna, viga, giros, F, excentricidad=0, diafragma=True):
    """columna, viga: (EA, GJ, EIy, EIz). giros: gamma de las columnas A, B, C, D.

    F: una fuerza (Fx, Fy) por piso, aplicada en el centro de la planta más la
    excentricidad (en y para Fx y en x para Fy). Sin diafragma, se reparte entre
    las cuatro esquinas. Barras: primero columnas, piso a piso; después vigas
    AB, BC, CD y DA de cada piso.
    """
    z, p = np.r_[0, np.cumsum(alturas)], len(alturas)
    xyz = [(x, y, c) for c in z for x, y in ((0, 0), (a, 0), (a, b), (0, b))]
    cols = [(4*i + j, 4*i + j + 4) for i in range(p) for j in range(1, 5)]
    vigas = [(4*i + j, 4*i + j % 4 + 1) for i in range(1, p + 1) for j in range(1, 5)]
    nudos = [[4*i + j for j in range(1, 5)] for i in range(1, p + 1)]
    dia, nod = [], {}
    for ns, (fx, fy) in zip(nudos, F):
        if diafragma:
            dia.append((ns, (a/2, b/2), (fx, fy, (fy - fx)*excentricidad)))
        else:
            nod.update({(n, d): f/4 for n in ns for d, f in ((0, fx), (1, fy))})
    return Espacial(xyz, cols + vigas, [columna]*len(cols) + [viga]*len(vigas),
                    {(j, d): 0 for j in range(1, 5) for d in range(6)}, nodales=nod,
                    gamma={e + 1: giros[e % 4] for e in range(len(cols))}, diafragmas=dia)
