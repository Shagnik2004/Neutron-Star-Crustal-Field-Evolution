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
for xm in (0.94, 0.96, 0.98):
    fig, ax = plt.subplots(figsize=(8, 6))
    for q, ls in zip(qs, lss):
        f = f"output/crustbd_X{xm:.2f}_P10_Q{q:.2f}.dat"
        if not os.path.exists(f): print("missing", f); continue
        d = np.loadtxt(f, comments="#")
        if d.ndim < 2 or len(d) < 3: print("empty", f); continue
        ax.plot(d[:, 0], np.log10(np.clip(np.abs(d[:, 1]), 1e-300, None)), "k", lw=1.0, ls=ls, label=rf"$Q={q:g}$")
    ax.set(xlim=(-1, 10), ylim=(-2, None), ylim=(-2, 2), xlabel=r"$\log_{10}\,(t/\mathrm{yr})$", ylabel=r"$\log_{10}\,(B_s/B_0)$")
    ax.legend(loc="upper left", fontsize=11)
    fig.tight_layout(); out = f"crustbd_X{xm:.2f}_P10.png"; fig.savefig(out, dpi=250); print("saved", out)
plt.show()
