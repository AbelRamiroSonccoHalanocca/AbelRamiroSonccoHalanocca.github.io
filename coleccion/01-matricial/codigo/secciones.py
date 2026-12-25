"""secciones.py: constantes de torsión y alabeo de secciones usuales."""
import numpy as np


def j_rectangulo(a, b):
    """J exacta de un rectángulo, por la serie de Fourier."""
    t, h = min(a, b), max(a, b)
    n = np.arange(1, 60, 2)
    return h*t**3/3 - 64*t**4/np.pi**5*np.sum(np.tanh(n*np.pi*h/(2*t))/n**5)


def j_abierta(placas):
    """Sección abierta de pared delgada. placas: lista de (longitud, espesor)."""
    return sum(h*t**3 for h, t in placas)/3


def j_cerrada(area_media, lados):
    """Tubo de una celda (Bredt). lados: lista de (longitud, espesor)."""
    return 4*area_media**2/sum(h/t for h, t in lados)


def j_diferencias(a, b, n=80):
    """J de un rectángulo resolviendo la función de tensiones en una malla."""
    from scipy.sparse import diags, identity, kron
    from scipy.sparse.linalg import spsolve
    D = lambda L: diags([1., -2., 1.], [-1, 0, 1], shape=(n - 1, n - 1))*(n/L)**2
    I = identity(n - 1)
    phi = spsolve((kron(D(a), I) + kron(I, D(b))).tocsc(), -2*np.ones((n - 1)**2))
    return 2*phi.sum()*(a/n)*(b/n)


def canal(h, b, tf, tw):
    """Canal de ala b y altura h entre ejes de placas.

    Devuelve I (flexión fuerte), e (del alma al centro de corte), J e Iw.
    """
    I = h**2*(h*tw + 6*b*tf)/12
    e = b**2*h**2*tf/(4*I)
    J = j_abierta([(b, tf), (b, tf), (h, tw)])
    Iw = tw*e**2*h**3/12 + tf*h**2/6*(e**3 + (b - e)**3)
    return I, e, J, Iw
