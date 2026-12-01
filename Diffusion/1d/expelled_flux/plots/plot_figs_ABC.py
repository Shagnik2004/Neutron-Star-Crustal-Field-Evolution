import os, sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

S = int(sys.argv[1]) if len(sys.argv) > 1 else 1
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans', 'Helvetica', 'Arial'],
    'mathtext.fontset': 'dejavusans', 'mathtext.default': 'it',
    'axes.linewidth': 0.8, 'axes.grid': False,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'xtick.major.size': 6, 'ytick.major.size': 6, 'xtick.minor.size': 3, 'ytick.minor.size': 3,
})
PAL = ['#0b3c8c', '#d1495b', '#00897b', '#e69f00']
outdir = 'output/plots_figs'
os.makedirs(outdir, exist_ok=True)
key_lines = []

def path(q, p, a):
    return f"output/ns1d_S{S}_N2000_Q{q:.2f}_I1_P{p:.1E}_A{a:05.2f}_B00.00.dat"

def make(name, fname, curves):
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    key_lines.append(f"{name}  (pasta sigma {'reduced 1000x' if S == 1 else 'unreduced'})")
    for k, (q, p, a, lab) in enumerate(curves):
        f = path(q, p, a)
        if not os.path.exists(f):
            key_lines.append(f"  MISSING: {lab}  ({f})")
            continue
        d = np.atleast_2d(np.loadtxt(f))
        ax.plot(d[:, 0], np.log10(np.maximum(d[:, 1], 1e-30)), color=PAL[k], lw=1.2)
        note = '' if d[-1, 0] >= 6.99 else f'  (partial, stops at log t = {d[-1, 0]:.2f})'
        key_lines.append(f"  {PAL[k]}  {lab}{note}")
    ax.set_xlim(-1, 7)
    ax.set_xlabel(r'$log\ (t/yr)$', fontsize=12)
    ax.set_ylabel(r'$log\ (B_s/B_0)$', fontsize=12)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.text(0.985, 0.02, 'Dasgupta & Konar 2026, in prep.', transform=ax.transAxes,
            ha='right', va='bottom', color='#0a2a66', fontsize=10, style='italic')
    fig.tight_layout()
    fig.savefig(f"{outdir}/{fname}", dpi=150)
    print(f"saved {outdir}/{fname}")
    return fig

A = [(0.0, 1.0, 1.0, 'injection every 1 yr'), (0.0, 10.0, 1.0, 'injection every 10 yr'),
     (0.0, 100.0, 1.0, 'injection every 100 yr')]
B = [(q, 1.0, 1.0, f'Q = {q}') for q in (0.0, 0.01, 0.05, 0.10)]
C = [(0.0, 1.0, 1.0, 'g_expelled = 10'), (0.0, 1.0, 2.0, 'g_expelled = 100'),
     (0.0, 1.0, 3.0, 'g_expelled = 1000')]
jobs = [("A: Q = 0, g_expelled = 10", f"figA_S{S}_Q0.00_P1-10-100_A01.00_B00.00.png", A),
        ("B: g_expelled = 10, injection every 1 yr", f"figB_S{S}_Q0.00-0.01-0.05-0.10_P1_A01.00_B00.00.png", B),
        ("C: Q = 0, injection every 1 yr", f"figC_S{S}_Q0.00_P1_A01.00-02.00-03.00_B00.00.png", C)]
for name, fname, curves in jobs:
    n0 = len(key_lines)
    fig = make(name, fname, curves)
    print("\n".join(key_lines[n0:]))
    plt.show()          # blocks until this window is closed, then the next plot is built
    plt.close(fig)
with open(f"{outdir}/colour_key.txt", "w") as fh:
    fh.write("\n".join(key_lines) + "\n")
