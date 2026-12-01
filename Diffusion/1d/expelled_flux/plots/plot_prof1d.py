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
N = 2000; x = 0.90 + np.arange(N) * 0.10 / (N - 1); dx = x[1] - x[0]
def cum(f):
    g = np.zeros(N); g[1:] = np.cumsum(dx * f(x[1:])); return g
def datta(x0, xw): return cum(lambda xi: np.exp(-(xi - x0)**2 / (2 * xw**2)) / (xw * np.sqrt(2 * np.pi)))
def crust(x0, w):  return cum(lambda xi: np.exp(-(xi - x0)**2 / w**2) / (w * np.sqrt(np.pi)))
prof = [("bd", 0.92, "-", r"expelled flux, $x_0=0.92$"), ("cr", 0.94, "--", r"crustal field, $x_0=0.94$"),
        ("cr", 0.96, "-.", r"crustal field, $x_0=0.96$"), ("cr", 0.98, ":", r"crustal field, $x_0=0.98$")]
fig, ax = plt.subplots(figsize=(8, 6))
for kind, x0, ls, lab in prof:
    g = datta(x0, 0.01) if kind == "bd" else crust(x0, 0.006)
    ax.plot(x, g / g[-1], "k", lw=1.2, ls=ls, label=lab)
ax.axvspan(0.923897, 0.929071, color="0.88", zorder=0)
ax.text(0.9265, 0.5, "pasta", rotation=90, ha="center", va="center", fontsize=10)
ax.set(xlim=(0.90, 1.0), ylim=(-0.03, 1.05), xlabel=r"$x = r/R$", ylabel=r"$g(x)/g(R)$")
ax.set_title(r"Initial $g$ profiles", fontsize=13); ax.legend(loc="center left", fontsize=11)
fig.tight_layout(); fig.savefig("g_profiles_konar_1d.png", dpi=250)
qs = (0.0, 0.1, 0.2, 0.3, 0.4); lss = ["-", "--", "-.", ":", (0, (3, 1, 1, 1, 1, 1))]
fig2, axs = plt.subplots(2, 2, figsize=(11, 8), sharex=True); axs = axs.ravel()
for ip, ax in enumerate(axs, start=1):
    for iq, q in enumerate(qs, start=1):
        f = f"output/prof{ip}_Q{iq}.dat"
        if not os.path.exists(f): print("missing", f); continue
        d = np.loadtxt(f, comments="#")
        ax.plot(d[:, 0], np.log10(np.clip(np.abs(d[:, 1]), 1e-300, None)), "k", lw=1.0, ls=lss[iq - 1], label=rf"$Q={q:g}$")
    ax.set_title(prof[ip - 1][3], fontsize=12); ax.set(xlabel=r"$\log\,(t/\mathrm{yr})$", ylabel=r"$\log\,(B_s/B_0)$")
    ax.legend(loc="lower left", fontsize=10)
fig2.suptitle(r"Surface field evolution, 1D", fontsize=14); fig2.tight_layout(); fig2.savefig("prof_evolution_1d.png", dpi=250)
print("saved g_profiles_konar_1d.png and prof_evolution_1d.png"); plt.show()
