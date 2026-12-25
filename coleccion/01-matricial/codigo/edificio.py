"""Rigideces laterales para modelos de corte. Unidades SI salvo indicación."""


def columna(E, I, h):
    """Rigidez lateral de una columna con ambos extremos impedidos de girar."""
    return 12*E*I/h**3


def diagonal(E, A, luz, h):
    """Rigidez lateral de una diagonal biarticulada en un vano de luz x h."""
    Ld2 = luz**2 + h**2
    return E*A/Ld2**0.5*(luz**2/Ld2)


def cadena(rigideces):
    """Edificio de corte: la base es el nudo 1 y el piso p, el nudo p+1."""
    return [(p, p + 1, k) for p, k in enumerate(rigideces, start=1)]
