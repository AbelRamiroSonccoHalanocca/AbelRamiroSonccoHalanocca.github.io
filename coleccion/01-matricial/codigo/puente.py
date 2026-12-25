"""puente.py: puente continuo de tres tramos del ejemplo integrador del capítulo 9."""
import numpy as np
from ligaduras import perfil_termico
from viga import Viga

LUCES, E, ALFA = (30, 40, 30), 30e6, 1e-5
CAPAS = [(0, .25, 4.), (.25, 1.75, .8), (1.75, 2., 8.)]         # cajón, simplificado


def gradiente(y, T0=15., d=.4, h=2.):
    """Temperatura: T0 en la cara superior, lineal hasta cero a la profundidad d."""
    return T0*max(0., 1 - (h - y)/d)


def seccion(T0=15.):
    return perfil_termico(CAPAS, lambda y: gradiente(y, T0), [1.6], ALFA, E)


def tablero(w=0, asientos=(0, 0, 0, 0), T0=0, n=10, luces=LUCES):
    """Viga con n elementos por tramo. Devuelve x, momentos y las cuatro reacciones."""
    s = seccion(T0)
    EI = E*s["I"]
    x = np.concatenate([[0]] + [np.linspace(a, a + L, n + 1)[1:]
                                for a, L in zip(np.r_[0, np.cumsum(luces)[:-1]], luces)])
    apoyos = {(k*n + 1, 0): v for k, v in enumerate(asientos)}
    cargas = [[("q", -w, -w), ("k", s["k0"])]]*(3*n)
    v = Viga(x, [EI]*(3*n), apoyos, cargas=cargas)
    M = np.array([-v.extremos(0)[1]] + [v.extremos(e)[3] for e in range(3*n)])
    return x, M, np.array([v.reacciones[a] for a in apoyos])
