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
N = 2000; x = np.linspace(0.90, 1.0, N); dx = x[1] - x[0]
# original Konar Ch.7 profile (g_profile_expelled_ch7): 1 + Gaussian on the surface side,
# curvature-matched decaying Gaussian on the core side
x0 = 0.925; sr = 0.006 / 2.3548; A = 9.5; sl = sr * np.sqrt((1 + A) / A)
g_orig = np.where(x >= x0, 1 + A * np.exp(-(x - x0)**2 / (2 * sr**2)), (1 + A) * np.exp(-(x - x0)**2 / (2 * sl**2)))
# stokes_bd: Urpin-Muslimov step (plateau 1) + pure Gaussian bump (peak 10, 0.90<x<0.94)
def stokes_bd(xm1, gw1=0.006, xm2=0.925, gw2=0.0025):
    t = np.where(x > 0.90, dx * np.exp(-(xm1 - x)**2 / gw1**2) / (gw1 * np.sqrt(np.pi)), 0.0)
    t = np.cumsum(t); t /= t.max()
    b = np.where((x > 0.90) & (x < 0.94), np.exp(-(xm2 - x)**2 / gw2**2), 0.0)
    return t + 10 * b / b.max()
fig, axs = plt.subplots(2, 2, figsize=(13, 9))
ax = axs[0, 0]
with np.errstate(divide="ignore"):
    ax.plot(x, np.log10(g_orig), "k", lw=1.0)
ax.set(xlim=(1.0, 0.90), ylim=(-0.1, 1.1), xlabel=r"$x\ (r/R)$", ylabel=r"$\log\,g(x)$")
print("original: peak g =", g_orig.max(), " log g =", np.log10(g_orig.max()), " at x =", x[g_orig.argmax()])
for ax, xm in zip(axs.flat[1:], (0.94, 0.96, 0.98)):
    g = stokes_bd(xm); ax.plot(x, g, "k", lw=1.0)
    ax.set(xlim=(0.92, 1.0), ylim=(0, 10.5), xlabel=r"$x\ (r/R)$", ylabel=r"$g$")
    print(f"stokes_bd xm1={xm}: peak =", g.max(), " surface =", g[-1])
fig.tight_layout(); fig.savefig("g_check2.png", dpi=250); plt.show()
