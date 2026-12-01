import os, sys
import numpy as np
import matplotlib.pyplot as plt

OUT = os.environ.get("OUT", "output_old")
GMAX = os.environ.get("GMAX", "../gmax_tmp")
SAVE = os.environ.get("SAVE") == "1"
DEST = os.environ.get("DEST") or os.path.expanduser("~/Downloads/NCRA Project/Plots/New Rep Plots")
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 11,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
                     "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True})
LS = ["-", "--", "-.", ":", (0, (3, 1, 1, 1, 1, 1))]
XL = r"$\log\ (t/\mathrm{yr})$"; YL = r"$\log\ (B_s/B_0)$"

def load(f):
    d = np.loadtxt(f, comments="#")
    return d[:, 0], np.log10(np.clip(np.abs(d[:, 1]), 1e-300, None))

def nof(P, Q): return f"{OUT}/chap5_S1000_P{P}_Xnone_Q{Q:.2f}.dat"

def stats(tag, t, y):
    v7 = np.interp(7.0, t, y)
    i = np.argmax(y >= np.log10(2.0))
    t2 = np.interp(np.log10(2.0), y[max(i-1, 0):i+1], t[max(i-1, 0):i+1]) if y.max() >= np.log10(2.0) else float("nan")
    print(f"  {tag:<18} log(Bs/B0) at 1e7 = {v7:6.3f}  (x{10**v7:9.1f})   doubles at log t = {t2:5.2f}")

def single(curves, name):
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for (t, y, lab), ls in zip(curves, LS):
        ax.plot(t, y, color="k", lw=1.1, ls=ls, label=lab)
    ax.set(xlim=(4, 7), ylim=(-3, 4), xlabel=XL, ylabel=YL)
    ax.legend(loc="upper left", fontsize=11, frameon=True, edgecolor="k", fancybox=False)
    fig.tight_layout()
    if SAVE:
        os.makedirs(DEST, exist_ok=True); fig.savefig(os.path.join(DEST, name), dpi=100)
        print("saved", os.path.join(DEST, name)); plt.close(fig)

print("Fig 26: periods, Q = 0")
c = []
for P in (1, 10, 100):
    t, y = load(nof(P, 0.0)); c.append((t, y, f"every {P} yr")); stats(f"every {P} yr", t, y)
single(c, "NoPre_1000x_Periods.png")

print("Fig 27: P = 1 yr, Q sweep")
c = []
for Q in (0.0, 0.01, 0.05, 0.1):
    t, y = load(nof(1, Q)); c.append((t, y, rf"$Q={Q:g}$")); stats(f"Q = {Q:g}", t, y)
single(c, "NoPre_1000x_Q.png")

print("Fig 28: P = 1 yr, Q = 0, g_max sweep")
c = []
for L, gm in ((1, 10), (2, 100), (3, 1000)):
    f = f"{GMAX}/gmax_{L}.dat"
    if not os.path.exists(f): print("  missing", f); continue
    t, y = load(f); c.append((t, y, rf"$g_{{\max}}={gm}$")); stats(f"g_max = {gm}", t, y)
single(c, "NoPre_1000x_gmax.png")
if not SAVE: plt.show()
