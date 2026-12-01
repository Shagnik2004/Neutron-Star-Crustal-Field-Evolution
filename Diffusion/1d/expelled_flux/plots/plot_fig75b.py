import os
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import MultipleLocator, AutoMinorLocator

S = 1                          # 0 = pasta sigma unreduced (pure diffusion), 1 = reduced 1000x
QS = [0.0, 0.05, 0.10]
LOGG = [1.0, 1.5, 2.0]         # one panel each
XLIM, YLIM = (3.0, 8.0), (-4.0, 1.0)
PAPER_STYLE = True             # False = black lines in different dash styles + legend in the first panel
FIG_W, FIG_H, LW = 15, 5, 0.9
CMAP, CMAP_RANGE = 'viridis', (0.10, 0.60)
WM_TEXT, WM_COLOR = 'Dasgupta & Konar 2026, in prep.', '#06195c'
DASH = ['-', '--', '-.']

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
PAL = ['#9d4edd', '#4b0082', '#0b3d91']   # deep blue, indigo, violet (Q = 0, 0.05, 0.10)

def path(q, lg):
    return f"output/ns1d_S{S}_N2000_Q{q:.2f}_I0_P0.0E+00_A00.00_B{lg:05.2f}_K0.926.dat"

fig, axes = plt.subplots(1, 3, figsize=(FIG_W, FIG_H), sharey=True)
print("colour key (same in every panel):", "; ".join(f"{PAL[k]} = Q {q}" for k, q in enumerate(QS)))
print("\n log g_max    Q      log(Bs/B0) at log t = 7     at log t = 8")
for ax, lg in zip(axes, LOGG):
    for k, q in enumerate(QS):
        f = path(q, lg)
        if not os.path.exists(f):
            print(f"  MISSING: {f}")
            continue
        d = np.atleast_2d(np.loadtxt(f))
        y = np.log10(np.maximum(d[:, 1], 1e-30))
        kw = dict(color=PAL[k]) if PAPER_STYLE else dict(color='k', ls=DASH[k])
        ax.plot(d[:, 0], y, lw=LW, label=rf'$Q={q}$', **kw)
        note = '' if d[:, 0].max() >= 7.99 else f'   PARTIAL: stops at log t = {d[:, 0].max():.2f}'
        print(f"   {lg:.1f}      {q:4.2f}        {np.interp(7, d[:, 0], y):8.3f}                {np.interp(8, d[:, 0], y):8.3f}{note}")
    ax.axhline(0, color='k', lw=0.6)
    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ax.set_title(rf'$log\,(g_{{max}})={lg:.1f}$', fontsize=13)
    ax.set_xlabel(r'$log\ (t/yr)$', fontsize=14)
    ax.xaxis.set_major_locator(MultipleLocator(1)); ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_major_locator(MultipleLocator(1)); ax.yaxis.set_minor_locator(AutoMinorLocator())
axes[0].set_ylabel(r'$log\ (B_s/B_0)$', fontsize=14)
if not PAPER_STYLE:
    axes[0].legend(fontsize=9, loc='lower left')
fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=0.4)
fig.text(axes[-1].get_position().x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR, fontsize=12, style='italic')
os.makedirs('output/plots_figs', exist_ok=True)
out = f"output/plots_figs/fig75_S{S}_Q0.00-0.05-0.10_I0_B01.00-01.50-02.00_K0.926.png"
fig.savefig(out, dpi=200)
print("\nsaved", out)
plt.show()
