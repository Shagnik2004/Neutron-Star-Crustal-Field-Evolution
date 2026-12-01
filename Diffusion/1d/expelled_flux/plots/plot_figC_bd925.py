import os
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import AutoMinorLocator

S = 1                      # 1 = pasta sigma reduced 1000x, 0 = unreduced
FIG_W, FIG_H = 8, 5
CMAP = 'viridis'           # or 'magma'
CMAP_RANGE = (0.10, 0.85)
LW = 0.8
XMIN = 3.0
WM_TEXT = 'Dasgupta & Konar 2026, in prep.'
WM_COLOR = '#06195c'
AMPS = [(1.0, 'g_expelled = 10'), (2.0, 'g_expelled = 100'), (3.0, 'g_expelled = 1000')]

def pick_font():
    for name in ['Times New Roman', 'Liberation Serif', 'Nimbus Roman', 'FreeSerif', 'TeX Gyre Termes']:
        try:
            fm.findfont(name, fallback_to_default=False)
            return name
        except ValueError:
            continue
    return 'DejaVu Serif'
FONT = pick_font()
print("font in use:", FONT)

plt.rcParams.update({
    'font.family': 'serif', 'font.serif': [FONT, 'DejaVu Serif'],
    'mathtext.fontset': 'stix', 'mathtext.default': 'it',
    'axes.linewidth': 0.9, 'axes.grid': False,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'xtick.major.size': 7, 'ytick.major.size': 7, 'xtick.minor.size': 3.5, 'ytick.minor.size': 3.5,
    'xtick.labelsize': 13, 'ytick.labelsize': 13,
})
cm = plt.get_cmap(CMAP)
PAL = [matplotlib.colors.to_hex(cm(v)) for v in np.linspace(*CMAP_RANGE, len(AMPS))]
outdir = 'output/plots_figs'
os.makedirs(outdir, exist_ok=True)

fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
print("colour key (plotting order):")
for k, (a, lab) in enumerate(AMPS):
    f = f"output/ns1d_S{S}_N2000_Q0.00_I1_P1.0E+00_A{a:05.2f}_B00.00_K0.925.dat"
    if not os.path.exists(f):
        print(f"  MISSING: {lab}  ({f})")
        continue
    d = np.atleast_2d(np.loadtxt(f))
    d = d[d[:, 0] <= 7.0001]
    note = '' if d[:, 0].max() >= 6.99 else f'   PARTIAL: stops at log t = {d[:, 0].max():.2f}'
    ax.plot(d[:, 0], np.log10(np.maximum(d[:, 1], 1e-30)), color=PAL[k], lw=LW)
    print(f"  {PAL[k]}  {lab}{note}")
ax.set_xlim(XMIN, 7)
ys = np.concatenate([ln.get_ydata()[ln.get_xdata() >= XMIN] for ln in ax.get_lines()])
pad = 0.05 * (ys.max() - ys.min())
ax.set_ylim(ys.min() - pad, ys.max() + pad)
ax.set_xlabel(r'$log\ (t/yr)$', fontsize=15)
ax.set_ylabel(r'$log\ (B_s/B_0)$', fontsize=15)
ax.xaxis.set_minor_locator(AutoMinorLocator())
ax.yaxis.set_minor_locator(AutoMinorLocator())
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.text(ax.get_position().x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR,
         fontsize=12, style='italic')
out = f"{outdir}/figC_S{S}_Q0.00_P1.0E+00_A01.00-02.00-03.00_B00.00_K0.925.png"
fig.savefig(out, dpi=200)
print("saved", out)
plt.show()
