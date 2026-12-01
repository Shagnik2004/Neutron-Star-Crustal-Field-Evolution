import glob, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm

root = os.path.expanduser(sys.argv[1]) if len(sys.argv) > 1 else "."
out_dir = os.path.join(root, "redo_plots"); os.makedirs(out_dir, exist_ok=True)

plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 13,
                     "axes.linewidth": 1.0, "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True, "xtick.minor.visible": True,
                     "ytick.minor.visible": True, "xtick.major.size": 6, "ytick.major.size": 6,
                     "xtick.minor.size": 3, "ytick.minor.size": 3})
XL = r"$\mathit{log\ (t/yr)}$"; YL = r"$\mathit{log\ (B_s/B_0)}$"

def find(name):
    hits = glob.glob(os.path.join(root, "**", name), recursive=True)
    hits = [h for h in hits if os.sep + "redo_plots" + os.sep not in h]
    new = [h for h in hits if "old_uniform_g" not in h]
    if new: return new[0]
    if hits:
        print("  WARNING: only an old_uniform_g copy found for", name); return hits[0]
    print("  MISSING:", name); return None

def load(f):
    d = np.loadtxt(f, comments="#")
    return d[:, 0], np.log10(np.clip(np.abs(d[:, 1]), 1e-300, None))

def tag(P): return f"{P:.1E}"                      # 1.0E+00
def ntag(v): return f"{v:05.2f}"                   # 01.00

def finish(fig, name):
    fig.text(0.985, 0.012, "Dasgupta & Konar 2026, in prep.", ha="right", va="bottom",
             style="italic", color="#0d1b5e", fontsize=11)
    path = os.path.join(out_dir, name); fig.savefig(path, dpi=200); plt.close(fig); print("saved", path)

def curves(files, colors, xlim, name, ylim=None):
    fig, ax = plt.subplots(figsize=(8, 5)); n = 0
    for f, c in zip(files, colors):
        if f is None: continue
        t, y = load(f); ax.plot(t, y, color=c, lw=1.2); n += 1
    if n == 0: plt.close(fig); return
    ax.set(xlim=xlim, xlabel=XL, ylabel=YL)
    if ylim: ax.set_ylim(*ylim)
    fig.tight_layout(rect=(0, 0.04, 1, 1)); finish(fig, name)

vir = lambda a, b, n: [cm.viridis(v) for v in np.linspace(a, b, n)]
Ps = (1.0, 10.0, 100.0); Ks = (0.94, 0.96, 0.98)

# ---- A: injection period, Q=0, A=1, B=0 ----
fA = {P: find(f"ns1d_S1_N2000_Q0.00_I1_P{tag(P)}_A01.00_B00.00.dat") for P in Ps}
curves([fA[P] for P in Ps], vir(0.1, 0.9, 3), (-1, 7), f"plot_ns1d_S1_N2000_Q0.00_I1_P{tag(1)}-{tag(10)}-{tag(100)}_A01.00_B00.00.png")
for P in Ps:
    curves([fA[P]], vir(0.1, 0.9, 3)[:1], (-1, 7), f"plot_ns1d_S1_N2000_Q0.00_I1_P{tag(P)}_A01.00_B00.00.png")

# ---- B: Q = 0, 0.01, 0.05, 0.10 at P=1, A=1, B=0 ----
Qs = (0.0, 0.01, 0.05, 0.10)
fB = [find(f"ns1d_S1_N2000_Q{q:.2f}_I1_P{tag(1)}_A01.00_B00.00.dat") for q in Qs]
curves(fB, vir(0.1, 0.9, 4), (3, 7), f"plot_ns1d_S1_N2000_Q0.00-0.01-0.05-0.10_I1_P{tag(1)}_A01.00_B00.00.png")

# ---- C: injection strength A = 1, 2, 3 at P=1, Q=0 ----
fC = [find(f"ns1d_S1_N2000_Q0.00_I1_P{tag(1)}_A{ntag(a)}_B00.00.dat") for a in (1.0, 2.0, 3.0)]
curves(fC, vir(0.1, 0.9, 3), (3, 7), f"plot_ns1d_S1_N2000_Q0.00_I1_P{tag(1)}_A01.00-02.00-03.00_B00.00.png")

# ---- D: pre-existing crustal step at Kc = 0.94, 0.96, 0.98 ----
dcol = vir(0.1, 0.65, 3)
fD = {(P, K): find(f"ns1d_S1_N2000_Q0.00_I1_P{tag(P)}_A01.00_B00.00_Kc{K:.3f}.dat") for P in Ps for K in Ks}
for K in Ks:
    curves([fD[(P, K)] for P in Ps], dcol, (3, 7), f"plot_ns1d_S1_N2000_Q0.00_I1_P{tag(1)}-{tag(10)}-{tag(100)}_A01.00_B00.00_Kc{K:.3f}.png")
for P in Ps:
    curves([fD[(P, K)] for K in Ks], dcol, (3, 7), f"plot_ns1d_S1_N2000_Q0.00_I1_P{tag(P)}_A01.00_B00.00_Kc0.940-0.960-0.980.png")

# ---- pure diffusion: Ch.7 profile at K = 0.926, no injection, log g_max = B ----
Bs = (1.0, 1.5, 2.0); Qp = (0.0, 0.05, 0.10); pcol = ["#0b2f9e", "#5a1f8a", "#2a0a5e"]
fig, axs = plt.subplots(1, 3, figsize=(15, 5), sharey=True); any_p = False
for ax, b in zip(axs, Bs):
    for q, c in zip(Qp, pcol):
        f = find(f"ns1d_S1_N2000_Q{q:.2f}_I0_P0.0E+00_A00.00_B{ntag(b)}_K0.926.dat")
        if f is None: continue
        t, y = load(f); ax.plot(t, y, color=c, lw=1.2); any_p = True
    ax.set(xlim=(3, 8), ylim=(-4, 1), xlabel=XL); ax.set_title(rf"$\mathit{{log\ (g_{{max}})\ =\ {b:.1f}}}$", fontsize=13)
axs[0].set_ylabel(YL)
if any_p:
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.subplots_adjust(wspace=0.02)
    finish(fig, "plot_ns1d_S1_N2000_Q0.00-0.05-0.10_I0_P0.0E+00_A00.00_B01.00-01.50-02.00_K0.926.png")
