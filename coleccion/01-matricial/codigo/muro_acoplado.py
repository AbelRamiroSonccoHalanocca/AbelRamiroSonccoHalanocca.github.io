"""muro_acoplado.py: dos muros iguales unidos por dinteles, con marco y con medio continuo."""
import numpy as np
from elementos import Barra, Marco

E, G = 25e6, 10e6                                   # kN/m2


def muro_acoplado(w=40, pisos=8, h=3, lw=3.6, t=.25, luz=1.2, canto=.60, dintel=1., corte=True,
                  brazos=True, k_base=np.inf):
    """w: carga lateral uniforme (kN/m). dintel: factor de EI y GA_s de los dinteles.

    k_base: rigidez al giro del apoyo de cada muro. brazos=False: ejes sin zona rígida.
    """
    l, A = lw + luz, t*lw
    GA = lambda a: G*a/1.2 if corte else np.inf
    muro = lambda: Barra(E*A, E*t*lw**3/12, GA(A))
    c = (lw/2, lw/2) if brazos else (0, 0)
    viga = lambda: Barra(E*t*canto, dintel*E*t*canto**3/12, dintel*GA(t*canto), c=c)
    xy = [(x, h*i) for i in range(pisos + 1) for x in (0, l)]
    n = lambda i, j: 2*i + j + 1
    barras = [(n(i, j), n(i + 1, j), muro()) for i in range(pisos) for j in (0, 1)]
    barras += [(n(i, 0), n(i, 1), viga()) for i in range(1, pisos + 1)]
    apoyos = {(a, d): 0 for a in (1, 2) for d in ((0, 1, 2) if np.isinf(k_base) else (0, 1))}
    resortes = {} if np.isinf(k_base) else {(1, 2): k_base, (2, 2): k_base}
    F = {(n(i, j), 0): w*h/2/(1 + (i == pisos)) for i in range(1, pisos + 1) for j in (0, 1)}
    m = Marco(xy, barras, apoyos, F, resortes)
    m.V = np.array([m.caras(2*pisos + i)[0] for i in range(1, pisos + 1)])      # dinteles
    m.M = np.array([[m.nudos(2*i + j)[2] for j in (1, 2)] for i in range(pisos)])
    m.N = np.array([-m.nudos(2*i + 1)[0] for i in range(pisos)])                # muro izquierdo
    m.deriva = m.u[::2, 0]
    return m


def continuo(x, w=40, h=3, H=24, lw=3.6, t=.25, luz=1.2, canto=.60, corte=True):
    """Axial T y flujo de cortante T' a distancia x del techo, y el parámetro alfa."""
    l, A, I, EIb = lw + luz, t*lw, t*lw**3/12, E*t*canto**3/12
    Phi = 12*EIb*1.2/(G*t*canto*luz**2) if corte else 0
    kd = 12*EIb/luz**3/(1 + Phi)
    alfa = np.sqrt(kd/h*(l*l/(2*E*I) + 2/(E*A)))
    r = kd/h*l/(2*E*I)*w/2/alfa**2                  # T = r (x^2 + 2/alfa^2) + ...
    B = -2*r/alfa**2
    C = -(2*r*H/alfa + B*np.sinh(alfa*H))/np.cosh(alfa*H)
    ch, sh = np.cosh(alfa*x), np.sinh(alfa*x)
    return r*(x*x + 2/alfa**2) + B*ch + C*sh, 2*r*x + alfa*(B*sh + C*ch), alfa
