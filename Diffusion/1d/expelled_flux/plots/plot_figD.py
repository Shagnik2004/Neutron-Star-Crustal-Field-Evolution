import os
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import AutoMinorLocator

S = int(os.environ.get('SIG', '1'))
FIG_W, FIG_H, LW = 8, 5, 0.8
CMAP, CMAP_RANGE = 'viridis', (0.10, 0.60)
XMIN = 3.0
WM_TEXT, WM_COLOR = 'Dasgupta & Konar 2026, in prep.', '#06195c'
CENTRES = [0.940, 0.960, 0.980]
PERIODS = [1.0, 10.0, 100.0]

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
PAL = [matplotlib.colors.to_hex(cm(v)) for v in np.linspace(*CMAP_RANGE, 3)]
os.makedirs('output/plots_figs', exist_ok=True)

def path(c, p):
    return f"output/ns1d_S{S}_N2000_Q0.00_I1_P{p:.1E}_A01.00_B00.00_Kc{c:.3f}.dat"

def draw(items, key_title):
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    print(key_title)
    for col, f, lab in items:
        if not os.path.exists(f):
            print(f"  MISSING: {lab}  ({f})")
            continue
        d = np.atleast_2d(np.loadtxt(f))
        d = d[d[:, 0] <= 7.0001]
        note = '' if d[:, 0].max() >= 6.99 else f'   PARTIAL: stops at log t = {d[:, 0].max():.2f}'
        ax.plot(d[:, 0], np.log10(np.maximum(d[:, 1], 1e-30)), color=col, lw=LW)
        print(f"  {col}  {lab}{note}")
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
    return fig

for p in PERIODS:      # one plot per injection period, the three step centres as curves (saved, not shown)
    fig = draw([(PAL[k], path(c, p), f'step at {c}') for k, c in enumerate(CENTRES)],
               f"[saved only] injection every {p:g} yr, curves = crustal-step centre")
    fig.savefig(f"output/plots_figs/figD_S{S}_Q0.00_P{p:.1E}_A01.00_B00.00_Kc0.940-0.960-0.980.png", dpi=200)
    plt.close(fig)

for c in CENTRES:      # one plot per step centre, the three injection periods as curves (shown)
    fig = draw([(PAL[k], path(c, p), f'injection every {p:g} yr') for k, p in enumerate(PERIODS)],
               f"crustal step at {c}, curves = injection period")
    out = f"output/plots_figs/figD_S{S}_Q0.00_P1.0E+00-1.0E+01-1.0E+02_A01.00_B00.00_Kc{c:.3f}.png"
    fig.savefig(out, dpi=200)
    print("saved", out)
    plt.show()
    plt.close(fig)
