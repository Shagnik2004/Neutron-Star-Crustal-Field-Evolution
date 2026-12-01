import numpy as np
import matplotlib
try:
    import tkinter
    matplotlib.use("TkAgg")
except Exception:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 12,
                     "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True})
N = 2000; x = 0.92 + np.arange(N) * 0.08 / (N - 1); dx = x[1] - x[0]
def profile(xm1):
    gc = np.cumsum(dx * np.exp(-(xm1 - x)**2 / 0.006**2) / (0.006 * np.sqrt(np.pi))); gc /= gc.max()
    gb = np.where((x > 0.90) & (x < 0.94), np.exp(-(0.925 - x)**2 / 0.0025**2), 0.0); gb = 10 * gb / gb.max()
    return gc + gb
for xm in (0.94, 0.96, 0.98):
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(x, profile(xm), "k", lw=1.0)
    ax.set(xlim=(0.92, 1.0), ylim=(0, 10.5), xlabel=r"$x\ (r/R)$", ylabel=r"$g$")
    fig.tight_layout(); fig.savefig(f"g_profile_X{xm:.2f}.png", dpi=250); print("saved", f"g_profile_X{xm:.2f}.png")
plt.show()
