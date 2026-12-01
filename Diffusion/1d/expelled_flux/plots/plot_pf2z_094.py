import os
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
qs = (0.0, 0.01, 0.05, 0.1, 0.2); lss = ["-", "--", "-.", ":", (0, (3, 1, 1, 1, 1, 1))]
for S in (10, 100, 1000):
    fig, axs = plt.subplots(1, 3, figsize=(16, 5), sharey=True)
    for ax, P in zip(axs, (1, 10, 100)):
        for q, ls in zip(qs, lss):
            f = f"output/ch7_X0.94_P{P}_S{S}_A2.0_B1.0_Q{q:.2f}.dat"
            if not os.path.exists(f): print("missing", f); continue
            d = np.loadtxt(f, comments="#")
            if d.ndim < 2 or len(d) < 3: print("empty", f); continue
            ax.plot(d[:, 0], np.log10(np.clip(np.abs(d[:, 1]), 1e-300, None)), "k", lw=1.0, ls=ls, label=rf"$Q={q:g}$")
        ax.set(xlim=(3, 7), ylim=(-1.5, 2), xlabel=r"$\log_{10}\,(t/\mathrm{yr})$")
        ax.set_title(rf"$\sigma_{{\rm pasta}}/{S}$, injection every {P} yr", fontsize=12)
        ax.legend(loc="lower left", fontsize=10)
    axs[0].set_ylabel(r"$\log_{10}\,(B_s/B_0)$")
    fig.tight_layout(); out = f"ch7_prefield094_A2_B1_S{S}_zoom.png"; fig.savefig(out, dpi=250); print("saved", out)
plt.show()
