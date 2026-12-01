import os, sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import MultipleLocator

EXACT = len(sys.argv) > 1 and sys.argv[1] == 'exact'
K = 1.0 if EXACT else 2.0          # 1 = subroutine exactly, exp(-u^2/w^2); 2 = without the root 2, exp(-u^2/(2 w^2))
TAG = 'exact' if EXACT else 'noroot2'
CENTRES = [0.94, 0.96, 0.98]       # xm1: centre of the crustal step
XM2, GW1, GW2, XL1, XL2, GPK = 0.926484, 0.006, 0.0025, 0.90, 0.94, 10.0   # as in stokes_bd
XLIM, YLIM = (0.915, 1.0), (0.0, 11.0)
FIG_W, FIG_H, LW = 7, 5, 0.9
YLABEL_ROT = 90
WM_TEXT, WM_COLOR = 'Dasgupta & Konar 2026, in prep.', '#06195c'

def pick_font():
    for name in ['Times New Roman', 'Liberation Serif', 'Nimbus Roman', 'FreeSerif', 'TeX Gyre Termes']:
        try:
            fm.findfont(name, fallback_to_default=False)
            return name
        except ValueError:
            continue
    return 'DejaVu Serif'
FONT = pick_font()
print("font in use:", FONT, "| version:", TAG)
plt.rcParams.update({
    'font.family': 'serif', 'font.serif': [FONT, 'DejaVu Serif'],
    'mathtext.fontset': 'stix', 'mathtext.default': 'it',
    'axes.linewidth': 0.8, 'axes.grid': False,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'xtick.major.size': 6, 'ytick.major.size': 6, 'xtick.minor.size': 3, 'ytick.minor.size': 3,
    'xtick.labelsize': 13, 'ytick.labelsize': 13,
})

NPTS = int(round((1.0 - 0.915) / (0.08 / 150))) + 1     # same grid spacing as the Fortran (0.08/150), starting at 0.915
x = np.linspace(0.915, 1.0, NPTS)
dx = x[1] - x[0]

def stokes_bd(xm1):
    term = dx * np.exp(-(xm1 - x)**2 / (K * GW1**2))
    t1 = np.where(x > XL1, np.cumsum(term), 0.0)
    t1 = t1 + 0.0   # the running sum starts at 0.915 instead of 0.90; the step lies far to the right, so its shape is unaffected
    t1 = t1 / t1.max()
    t2 = np.where((x > XL1) & (x < XL2), np.exp(-(XM2 - x)**2 / (K * GW2**2)), 0.0)
    t2 = GPK * t2 / t2.max()
    return t1 + t2

gv = lambda g, v: float(g[int(np.argmin(abs(x - v)))])
print("\n step centre   peak g   g(0.92)   g(1.0)   dip minimum between 0.93 and the step   (expelled flux at %.6f)" % XM2)
for c in CENTRES:
    g = stokes_bd(c)
    m = (x > 0.93) & (x < c)
    print(f"    {c:.2f}      {g.max():7.3f}  {gv(g, 0.92):8.3f}  {gv(g, 1.0):7.3f}   {g[m].min():8.4f} at x = {x[m][np.argmin(g[m])]:.4f}")

os.makedirs('output/plots_figs', exist_ok=True)
for c in CENTRES:
    g = stokes_bd(c)
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.plot(x, g, 'k', lw=LW)
    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ax.set_xlabel(r'$x\ (r/R)$', fontsize=15)
    ax.set_ylabel(r'$g(x)$', fontsize=15)
    ax.xaxis.set_major_locator(MultipleLocator(0.02)); ax.xaxis.set_minor_locator(MultipleLocator(0.01))
    ax.yaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_minor_locator(MultipleLocator(0.5))
    ax.tick_params(axis='y', labelrotation=YLABEL_ROT)
    plt.setp(ax.get_yticklabels(), va='center')
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.text(ax.get_position().x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR, fontsize=12, style='italic')
    out = f'output/plots_figs/g_BD_{TAG}_xm1_{c:.3f}_clean.png'
    fig.savefig(out, dpi=200)
    print("saved", out)
    plt.show()
    plt.close(fig)
