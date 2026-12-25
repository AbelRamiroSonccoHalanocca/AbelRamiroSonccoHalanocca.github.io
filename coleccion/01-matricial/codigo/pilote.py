"""Pilote axial con fricción lateral elástica: modelo discreto y solución exacta."""
from math import sqrt, tanh
from matricial import resolver


def discreto(n, EA, L, ks, P=1.0, kb=0.0):
    """n elementos; el suelo se une al nudo fijo n+2. Devuelve u de los nudos del pilote."""
    h, suelo = L/n, n + 2
    el = [(i, i + 1, EA/h) for i in range(1, n + 1)]
    el += [(i, suelo, ks*h*(0.5 if i in (1, n + 1) else 1.0)) for i in range(1, n + 2)]
    if kb:
        el.append((n + 1, suelo, kb))
    return resolver(n + 2, el, {1: P}, {suelo: 0.0})[0][:-1]


def rigidez_exacta(EA, L, ks, kb=0.0):
    lam = sqrt(ks/EA)
    t, b = tanh(lam*L), kb/(EA*lam)
    return EA*lam*(t + b)/(1 + b*t)
