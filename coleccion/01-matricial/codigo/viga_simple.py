"""Viga simplemente apoyada con carga uniforme w (positiva hacia abajo). Unidades SI."""


def flecha(x, L, w, EI):
    """Desplazamiento v(x), positivo hacia arriba."""
    return -w/(24*EI)*(x**4 - 2*L*x**3 + L**3*x)


def momento(x, L, w):
    """Momento flector M(x), positivo si tracciona la fibra inferior."""
    return w*x*(L - x)/2
