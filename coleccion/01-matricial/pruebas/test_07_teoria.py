"""Capítulo 7: teoremas y programas."""
import numpy as np
import pytest
import sympy as sp
from espacial import Espacial, ejes, equivalentes, parrilla, rigidez_local, rigidez_parrilla
from portico import Portico
from secciones import canal, j_abierta, j_cerrada, j_diferencias, j_rectangulo

ap = pytest.approx
COL = (3.75e6, 25e6/2.4*j_rectangulo(.3, .5), 78125, 28125)


def fijos(*n, g=6):
    return {(a, d): 0 for a in n for d in range(g)}


def balcon(beta=.5, **k):
    k = {"nodales": {(2, 0): -40}, "apoyos": fijos(1, 3, g=3), **k}
    return parrilla([(0, 0), (3, 0), (3, 3)], [(1, 2), (3, 2)], 18e3, beta*18e3, **k)


def test_producto_vectorial_y_rotacion():
    R, _ = ejes((0, 0, 0), (2, 3, 6), gamma=30)
    a, b = np.array([1., -2, 3]), np.array([.5, 4, -1])
    assert np.cross(R @ a, R @ b) == ap(R @ np.cross(a, b))
    Q = np.diag([1, 1, -1.]) @ R
    assert np.cross(Q @ a, Q @ b) == ap(-Q @ np.cross(a, b))
    assert np.cross([0, 0, 1e-3], [5, 8, 0]) == ap([-.008, .005, 0])


@pytest.mark.parametrize("n", [(1, 0, 0), (0, 1, 0), (2, 3, 6), (-3, 1, -2), (0, 0, 1), (0, 0, -1)])
def test_ternas(n):
    R, L = ejes((0, 0, 0), n)
    assert R @ R.T == ap(np.eye(3), abs=1e-12) and np.linalg.det(R) == ap(1)
    u, h = np.array(n)/L, np.hypot(*np.array(n[:2])/L)
    if h:
        assert R == ap(np.array([u, [-u[1]/h, u[0]/h, 0], [-u[0]*u[2]/h, -u[1]*u[2]/h, h]]), abs=1e-12)
    elif n[2] > 0:
        assert R == ap(np.array([[0, 0, 1], [0, -1, 0], [1, 0, 0]]))


def test_saint_venant_simbolico():
    """Elipse: función de alabeo conocida, contorno, y J = Ip - int |grad w|^2."""
    a, b, r, f = sp.symbols("a b r f", positive=True)
    y, z = sp.symbols("y z", real=True)
    w = -(a**2 - b**2)/(a**2 + b**2)*y*z
    assert sp.simplify(w.diff(y, 2) + w.diff(z, 2)) == 0
    n = (y/a**2, z/b**2)
    c = (w.diff(y)*n[0] + w.diff(z)*n[1] - (z*n[0] - y*n[1])).subs({y: a*sp.cos(f), z: b*sp.sin(f)})
    assert sp.simplify(c) == 0
    integra = lambda g: sp.integrate(sp.integrate(sp.expand(
        g.subs({y: a*r*sp.cos(f), z: b*r*sp.sin(f)})*a*b*r), (r, 0, 1)), (f, 0, 2*sp.pi))
    J = integra(y**2 + z**2) - integra(w.diff(y)**2 + w.diff(z)**2)
    assert sp.simplify(J - sp.pi*a**3*b**3/(a**2 + b**2)) == 0


def test_rectangulos():
    tabla = {1: .1406, 1.2: .1661, 1.5: .1958, 2: .2287, 3: .2633, 5: .2913, 10: .3123}
    for h, c in tabla.items():
        assert j_rectangulo(1, h)/h == ap(c, abs=6e-5) and j_diferencias(1, h)/h == ap(c, rel=2e-3)
        assert j_rectangulo(1, h) < h*(1 + h*h)/12
    assert j_rectangulo(1, 4)/4 == ap(.2808, abs=5e-5)
    assert j_rectangulo(.3, .5) == ap(2.816e-3, abs=5e-7) and COL[1] == ap(29336, abs=1)


def test_bredt():
    assert j_cerrada(150**2, [(600, 6)]) == ap(2.025e7) and j_abierta([(600, 6)]) == ap(43200)
    r, t = 100, 5
    assert j_cerrada(np.pi*r*r, [(2*np.pi*r, t)])/j_abierta([(2*np.pi*r, t)]) == ap(1200)


def test_bredt_queda_por_debajo_en_la_columna_hueca():
    """Membrana con el hueco mantenido plano (rigidez muy grande dentro de él)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    n, a = 120, .3
    h, N = a/n, n + 1
    x = (np.arange(n) + .5)*h
    dentro = (abs(x - a/2) < .1)[:, None] & (abs(x - a/2) < .1)
    k = np.where(dentro, 1e6, 1.)
    num, fil, col, val = np.arange(N*N).reshape(N, N), [], [], []
    ke = np.array([[4, -1, -2, -1], [-1, 4, -1, -2], [-2, -1, 4, -1], [-1, -2, -1, 4]])/6
    q = np.stack([num[:-1, :-1], num[1:, :-1], num[1:, 1:], num[:-1, 1:]], -1).reshape(-1, 4)
    fil, col = np.repeat(q, 4, 1).ravel(), np.tile(q, (1, 4)).ravel()
    K = coo_matrix(((k.ravel()[:, None]*ke.ravel()).ravel(), (fil, col))).tocsc()
    libres = num[1:-1, 1:-1].ravel()
    J = 2*h*h*spsolve(K[libres][:, libres], np.full(libres.size, 2*h*h)).sum()
    assert j_cerrada(.25**2, [(1., .05)]) == ap(7.8125e-4) and 7.8125e-4 < J < 1.15*7.8125e-4


def test_parrilla_local_y_global():
    b, g, i, t = 12*18e3/27, 6*18e3/9, 6e3, 3e3
    k = rigidez_parrilla(18e3, 9e3, 3)
    assert k == ap(np.array([[b, 0, -g, -b, 0, -g], [0, t, 0, 0, -t, 0], [-g, 0, 4*i, g, 0, 2*i],
                             [-b, 0, g, b, 0, g], [0, -t, 0, 0, t, 0], [-g, 0, 2*i, g, 0, 4*i]]))
    assert np.linalg.matrix_rank(k) == 3
    c, s = .6, .8
    T = np.kron(np.eye(2), np.array([[1, 0, 0], [0, c, s], [0, -s, c]]))
    K = (T.T @ k @ T)
    assert K[:3, :3] == ap(np.array([[b, g*s, -g*c], [g*s, t*c*c + 4*i*s*s, (t - 4*i)*c*s],
                                     [-g*c, (t - 4*i)*c*s, t*s*s + 4*i*c*c]]))
    assert K[3, 4:] == ap([-g*s, g*c])


@pytest.mark.parametrize("beta", [1e-4, .1, .5, 2, 1e4])
def test_balcon(beta):
    p, PL = balcon(beta), 120
    assert -p.u[1, 2] == ap(40*27/24/18e3*(4 + beta)/(1 + beta), rel=1e-6)
    assert p.extremos(1)[4] == ap(-PL/2*(2 + beta)/2/(1 + beta), rel=1e-6)
    assert p.esfuerzos(1, 1)[3] == ap(PL/4*beta/(1 + beta), rel=1e-6)


def test_matriz_espacial():
    L = 4
    k = rigidez_local(*COL, L)
    a, t = COL[0]/L, COL[1]/L
    (by, gy, iy), (bz, gz, iz) = [(12*e/L**3, 6*e/L**2, e/L) for e in COL[2:]]
    k11 = np.diag([a, bz, by, t, 4*iy, 4*iz]); k11[1, 5] = k11[5, 1] = gz; k11[2, 4] = k11[4, 2] = -gy
    k12 = np.diag([-a, -bz, -by, -t, 2*iy, 2*iz]); k12[1, 5], k12[5, 1], k12[2, 4], k12[4, 2] = gz, -gz, -gy, gy
    assert k[:6, :6] == ap(k11) and k[:6, 6:] == ap(k12) and k == ap(k.T)
    assert np.linalg.matrix_rank(k) == 6 and (a, by, bz) == ap((937500, 14648, 5273), rel=1e-4)


def test_movimientos_rigidos():
    xi, xj, w, d = np.array([1, -2, .5]), np.array([3, 1, 6.5]), np.array([1, -2, 3])*1e-3, [.01, .02, -.01]
    R, L = ejes(xi, xj, gamma=30)
    T = np.kron(np.eye(4), R)
    u = np.r_[d + np.cross(w, xi), w, d + np.cross(w, xj), w]
    assert T.T @ rigidez_local(*COL, L) @ T @ u == ap(np.zeros(12), abs=1e-7)


def test_coincide_con_el_portico_plano():
    """El caso conductor del capítulo 6, en el plano xz y en el plano yz."""
    f = Portico([(0, 0), (0, 4), (6, 4), (6, 0)], [(1, 2), (2, 3), (4, 3)], 1.2e6, 24e3,
                fijos(1, 4, g=3), {2: [("h", 32)]}, {(2, 0): 45})
    for eje, giro in ((0, 4), (1, 3)):
        xyz = [(0, 0, 0), (0, 0, 4), (6, 0, 4), (6, 0, 0)]
        xyz = [(x, 0, z) if eje == 0 else (0, x, z) for x, _, z in xyz]
        p = Espacial(xyz, [(1, 2), (2, 3), (4, 3)], (1.2e6, 1e4, 24e3, 24e3), fijos(1, 4),
                     {2: [("g", 0, 0, -32)]}, {(2, eje): 45})
        signo = -1 if eje == 0 else 1               # giro y = -(giro del plano xz)
        plano = f.u.reshape(-1, 3)
        assert p.u[:, [eje, 2]] == ap(plano[:, :2], abs=1e-10) and p.u[:, giro] == ap(signo*plano[:, 2], abs=1e-10)


def test_esfuerzos_llegan_al_otro_extremo():
    q = [("g", 1, -2, -3), ("P", 5, 4, -9, 2.), ("t", 1.5)]
    p = Espacial([(0, 0, 0), (2, 3, 6), (6, 3, 5)], [(1, 2), (2, 3)], COL, fijos(1, 3), {1: q}, gamma={1: 25})
    f = p.extremos(1)
    assert p.esfuerzos(1, 7.) == ap(np.r_[f[6], -f[7:9], f[9:]], abs=1e-8)
    R = np.array([p.reacciones[1, d] + p.reacciones[3, d] for d in range(3)])
    assert R == ap([-12, 10, 30])
    M = sum(np.cross(p.xyz[a - 1], [p.reacciones[a, d] for d in range(3)]) + [p.reacciones[a, d] for d in (3, 4, 5)]
            for a in (1, 3))
    n, P = np.array([2, 3, 6])/7, np.array([5, 4, -9])
    carga = np.cross([1, 1.5, 3], 7*np.array([1, -2, -3])) + np.cross(2*n, P) + 1.5*7*n
    assert M == ap(-carga)


def test_diafragma_es_un_cuerpo_rigido():
    from edificio3d import edificio
    p = edificio(5, 8, (4, 3), COL, COL, (0, 0, 90, 90), [(60, 20), (100, 0)])
    for piso, (U, V, G) in enumerate(p.pisos, 1):
        for x, u in zip(p.xyz[4*piso:4*piso + 4], p.u[4*piso:4*piso + 4]):
            assert u[[0, 1, 5]] == ap([U - (x[1] - 4)*G, V + (x[0] - 2.5)*G, G])


def test_conteo():
    from edificio3d import edificio
    col = COL
    for bases, gh in ((6, 48), (3, 36)):
        p = edificio(5, 8, (4, 3), col, col, (0,)*4, [(1, 0), (1, 0)], diafragma=False)
        assert 6*len(p.barras) + 4*bases - 6*len(p.xyz) == gh
    with pytest.raises(ValueError):
        balcon(apoyos={(1, 0): 0, (3, 0): 0})


def test_ejes_principales_del_angulo():
    b, t = sp.symbols("b t", positive=True)
    s = sp.symbols("s")
    I = sp.integrate(t*(s - b/4)**2, (s, 0, b)) + b*t*b**2/16
    P = 2*sp.integrate(-b/4*t*(s - b/4), (s, 0, b))
    assert sp.simplify(I - sp.Rational(5, 24)*b**3*t) == 0 and sp.simplify(P + b**3*t/8) == 0
    y, z = np.random.default_rng(1).normal(size=(2, 500)); z = z + .6*y
    Iy, Iz, Iyz = (z*z).sum(), (y*y).sum(), (y*z).sum()
    g = np.arctan2(2*Iyz, Iz - Iy)/2
    assert ((y*np.cos(g) + z*np.sin(g))*(-y*np.sin(g) + z*np.cos(g))).sum() == ap(0, abs=1e-9)


def test_canal_y_alabeo_por_integracion():
    h, b, tf, tw = .2, .075, .01, .006
    I, e, J, Iw = canal(h, b, tf, tw)
    s = (np.arange(4000) + .5)/4000
    z, wa, A = h*(s - .5), e*h*(s - .5), tw*h/4000
    ala, B = h/2*(e - b*s), tf*b/4000
    assert (wa*z).sum()*A + 2*(ala*h/2).sum()*B == ap(0, abs=1e-12)
    assert (wa**2).sum()*A + 2*(ala**2).sum()*B == ap(Iw, rel=1e-6)
    assert Iw == ap(tf*b**3*h*h/12*(3*b*tf + 2*h*tw)/(6*b*tf + h*tw))


def test_ecuacion_de_alabeo():
    from scipy.integrate import solve_bvp
    for lL, k in ((.5, .08), (1, .24), (2, .52), (3, .67), (5, .80), (10, .90)):
        x = np.linspace(0, 1, 101)
        r = solve_bvp(lambda x, y: [y[1], lL**2*(y[0] - 1), y[0]],
                      lambda a, b: [a[0], b[1], a[2]], x, np.zeros((3, 101)))
        assert r.y[2, -1] == ap(1 - np.tanh(lL)/lL, rel=1e-4) and r.y[2, -1] == ap(k, abs=.0051)
