import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
    "axes.linewidth": 0.6, "lines.linewidth": 1.6, "legend.frameon": True, "legend.framealpha": 0.95,
    "legend.edgecolor": GRID, "legend.fontsize": 8, "savefig.bbox": "tight", "figure.dpi": 150,
})
def bode_axes(h=3.6):
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.4, h), sharex=True, gridspec_kw=dict(hspace=0.08))
    for a in (a1, a2):
        a.set_xscale("log"); a.grid(True, which="both", color=GRID, linewidth=0.4)
        a.grid(True, which="major", color="#c4c4c4", linewidth=0.6)
    a2.set_xlabel("Frequency $f$ (Hz)")
    return fig, a1, a2
