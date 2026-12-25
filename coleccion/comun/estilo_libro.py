"""Estilo común de los gráficos de la colección (matplotlib)."""
import subprocess
import matplotlib as mpl
from matplotlib import font_manager

AZUL, TERRA, GRIS, AZULOSC = "#2A5FA5", "#C0562B", "#5F6B73", "#1F3A5F"
SERIES = [AZUL, TERRA, AZULOSC, GRIS]
TRAZOS = ["-", "--", "-.", ":"]     # el trazo distingue las series en blanco y negro
ANCHO = 5.5                         # ancho útil de una figura, en pulgadas


def activar():
    """Registra Libertinus (la fuente del libro) y fija el estilo."""
    for forma in ("Regular", "Italic", "Bold"):
        r = subprocess.run(["kpsewhich", f"LibertinusSerif-{forma}.otf"],
                           capture_output=True, text=True).stdout.strip()
        if r:
            font_manager.fontManager.addfont(r)
    mpl.rcParams.update({
        "font.family": "Libertinus Serif", "font.size": 10,
        "mathtext.fontset": "custom", "mathtext.rm": "Libertinus Serif",
        "mathtext.it": "Libertinus Serif:italic", "mathtext.bf": "Libertinus Serif:bold",
        "figure.figsize": (ANCHO, 2.7), "figure.constrained_layout.use": True,
        "axes.prop_cycle": mpl.cycler(color=SERIES, linestyle=TRAZOS),
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": GRIS, "axes.linewidth": 0.7, "axes.grid": True,
        "grid.color": "#DDE1E4", "grid.linewidth": 0.5, "lines.linewidth": 1.7,
        "xtick.color": GRIS, "ytick.color": GRIS, "legend.frameon": False,
    })
