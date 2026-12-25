"""dibujo.py: esquemas de N, V, M y deformada de un pórtico calculado con portico.py."""
import numpy as np
import estilo_libro as estilo


def dibujar(ax, p, que, escala, titulo=None, etiquetas=(), decimales=0):
    """que: "N", "V", "M" o "def". escala: metros de dibujo por unidad (o por metro).

    El momento se dibuja del lado traccionado. etiquetas: (barra, s, dx, dy) en puntos.
    """
    for e in range(1, len(p.barras) + 1):
        i, _ = p.barras[e - 1]
        T, L = p.T[e - 1], p.L[e - 1]
        ex, ey = T[0, :2], T[1, :2]                     # ejes locales
        s = np.linspace(0, L, 201)
        eje = p.xy[i - 1] + np.outer(s, ex)
        N, V, M, v = p.esfuerzos(e, s)
        discontinua = que == "def"
        ax.plot(*eje.T, color=estilo.GRIS if discontinua else estilo.AZULOSC,
                lw=.8 if discontinua else 1.6, ls=":" if discontinua else "-")
        if discontinua:
            ul = T @ p.u[p.destinos[e - 1]]
            u = ul[0] + (ul[3] - ul[0])*s/L
            c = eje + escala*(np.outer(u, ex) + np.outer(v, ey))
            ax.plot(*c.T, color=estilo.AZUL, ls="-", lw=1.6)
            continue
        val = {"N": N, "V": V, "M": M}[que]
        c = eje + escala*np.outer(-val if que == "M" else val, ey)
        ax.fill(*np.vstack([eje[:1], c, eje[-1:]]).T, facecolor="#E6EDF6", edgecolor=estilo.AZUL, lw=.9, ls="-")
        for b, s0, dx, dy in etiquetas:
            if b == e:
                k = np.abs(s - s0).argmin()
                t = f"{abs(val[k]) if que == 'M' else val[k]:.{decimales}f}".replace("-", "−")
                ax.annotate(t, c[k], (dx, dy), textcoords="offset points", fontsize=8.5,
                            color=estilo.AZULOSC, ha="center", va="center",
                            bbox=dict(fc="white", ec="none", pad=.4, alpha=.8))
    ax.set_aspect("equal"); ax.axis("off"); ax.margins(.07)
    if titulo:
        ax.set_title(titulo, fontsize=10, pad=9)
