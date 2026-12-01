import os
import numpy as np
import matplotlib
try:
    import tkinter
    matplotlib.use("TkAgg")
except Exception:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 11,
                     "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True})
N = 2000; x = 0.92 + np.arange(N) * 0.08 / (N - 1); dx = x[1] - x[0]
def profile(xm1):
    gc = np.cumsum(dx * np.exp(-(xm1 - x)**2 / 0.006**2) / (0.006 * np.sqrt(np.pi))); gc /= gc.max()
    gb = np.where((x > 0.90) & (x < 0.94), np.exp(-(0.925 - x)**2 / 0.0025**2), 0.0); gb = 10 * gb / gb.max()
    return gc + gb
xms = (0.94, 0.96, 0.98)
fig, axs = plt.subplots(3, 1, figsize=(6, 11), sharex=True)
for ax, xm in zip(axs, xms):
    ax.plot(x, profile(xm), "k", lw=1.0)
    ax.set(xlim=(0.92, 1.0), ylim=(0, 10.5), ylabel=r"$g$"); ax.set_title(rf"crustal field centred at $x={xm}$", fontsize=11)
axs[-1].set_xlabel(r"$x\ (r/R)$")
fig.tight_layout(); fig.savefig("g_profiles_stokes_bd.png", dpi=250)
qs = (0.0, 0.01, 0.05, 0.1, 0.2); lss = ["-", "--", "-.", ":", (0, (3, 1, 1, 1, 1, 1))]
fig2, axs = plt.subplots(3, 3, figsize=(14, 11), sharex=True)
for r, xm in enumerate(xms):
    for c, P in enumerate((1, 10, 100)):
        ax = axs[r, c]
        for q, ls in zip(qs, lss):
            f = f"output/crustbd_X{xm:.2f}_P{P}_Q{q:.2f}.dat"
            if not os.path.exists(f): continue
            d = np.atleast_2d(np.loadtxt(f, comments="#"))
            if d.shape[0] < 3: continue
            ax.plot(d[:, 0], np.log10(np.clip(np.abs(d[:, 1]), 1e-300, None)), "k", lw=1.0, ls=ls, label=rf"$Q={q:g}$")
        ax.axvline(4, color="0.5", lw=0.8, ls=":")
        ax.set_title(rf"$x_c={xm}$, injection every {P} yr", fontsize=10)
        if r == 2: ax.set_xlabel(r"$\log\,(t/\mathrm{yr})$")
        if c == 0: ax.set_ylabel(r"$\log\,(B_s/B_0)$")
        if r == 0 and c == 0: ax.legend(loc="upper left", fontsize=9)
fig2.suptitle(r"1D, pasta $\sigma$ reduced $1000\times$; dotted line: injection stops", fontsize=13)
fig2.tight_layout(); fig2.savefig("crustbd_evolution.png", dpi=250)
print("saved g_profiles_stokes_bd.png and crustbd_evolution.png"); plt.show()
