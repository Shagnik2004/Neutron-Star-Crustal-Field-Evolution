import sys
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
uselog = len(sys.argv) > 1 and sys.argv[1] == "log"
N = 2000; x = np.linspace(0.90, 1.0, N); dx = x[1] - x[0]
amp = 10**2 - 1; x0 = 0.926484; sr = 0.006 / 2.3548; sl = sr * np.sqrt((1 + amp) / amp)
bump = np.where(x >= x0, amp * np.exp(-(x - x0)**2 / (2 * sr**2)), amp * np.exp(-(x - x0)**2 / (2 * sl**2)))
gw1 = 0.006; xm1 = 0.94
step = np.cumsum(dx * np.exp(-(xm1 - x)**2 / gw1**2) / (gw1 * np.sqrt(np.pi))); step = 10 * step / step.max()
profiles = [("Normal profile", 1.0 + bump), (r"With pre-existing field at $x=0.94$", step + bump)]
fig, axs = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
for ax, (name, g) in zip(axs, profiles):
    ax.plot(x, np.log10(g) if uselog else g, "k", lw=1.0)
    ax.set(xlim=(0.90, 1.0), xlabel=r"$x\ (r/R)$"); ax.set_title(name, fontsize=12)
    print(name, " g(peak) =", g.max(), " at x =", x[g.argmax()], " g(surface) =", g[-1])
axs[0].set_ylabel(r"$\log_{10}\,g$" if uselog else r"$g$")
fig.tight_layout(); fig.savefig("g_check_log.png" if uselog else "g_check.png", dpi=250); plt.show()
