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
fig, ax = plt.subplots(figsize=(8, 6))
for q, ls in zip(qs, lss):
    f = f"output/crustbd_X0.98_P10_A2.0_B1.0_Q{q:.2f}.dat"
    if not os.path.exists(f): print("missing", f); continue
    d = np.loadtxt(f, comments="#")
    ax.plot(d[:, 0], np.log10(np.clip(np.abs(d[:, 1]), 1e-300, None)), "k", lw=1.0, ls=ls, label=rf"$Q={q:g}$")
ax.set(xlim=(0, 10), ylim=(-2, 3), xlabel=r"$\log_{10}\,(t/\mathrm{yr})$", ylabel=r"$\log_{10}\,(B_s/B_0)$")
ax.legend(loc="upper left", fontsize=11)
fig.tight_layout(); fig.savefig("crustbd_X0.98_P10_A2_B1.png", dpi=250); print("saved crustbd_X0.98_P10_A2_B1.png")
plt.show()
