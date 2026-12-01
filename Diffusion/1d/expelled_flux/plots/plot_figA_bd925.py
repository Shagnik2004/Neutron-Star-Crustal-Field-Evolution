import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import AutoMinorLocator

S = 1                      # 1 = pasta sigma reduced 1000x, 0 = unreduced
FIG_W, FIG_H = 8, 5        # inches (try 7x5 or 8x4)
CMAP = 'viridis'           # or 'magma'
CMAP_RANGE = (0.10, 0.85)  # avoids the pale end of the map
WM_TEXT = 'Dasgupta & Konar 2026, in prep.'
WM_COLOR = '#06195c'       # dark navy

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
if FONT != 'Times New Roman':
    print("  (Times New Roman not found; for it: sudo apt install ttf-mscorefonts-installer)")

plt.rcParams.update({
    'font.family': 'serif', 'font.serif': [FONT, 'DejaVu Serif'],
    'mathtext.fontset': 'stix', 'mathtext.default': 'it',
    'axes.linewidth': 0.9, 'axes.grid': False,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'xtick.major.size': 7, 'ytick.major.size': 7, 'xtick.minor.size': 3.5, 'ytick.minor.size': 3.5,
    'xtick.labelsize': 13, 'ytick.labelsize': 13,
})
periods = [1.0, 10.0, 100.0]
cm = plt.get_cmap(CMAP)
PAL = [matplotlib_color for matplotlib_color in
       [__import__('matplotlib').colors.to_hex(cm(v)) for v in np.linspace(*CMAP_RANGE, len(periods))]]
outdir = 'output/plots_figs'
os.makedirs(outdir, exist_ok=True)

def load(p):
    f = f"output/ns1d_S{S}_N2000_Q0.00_I1_P{p:.1E}_A01.00_B00.00_K0.925.dat"
    if not os.path.exists(f):
        print("MISSING:", f)
        return None
    d = np.atleast_2d(np.loadtxt(f))
    d = d[d[:, 0] <= 7.0001]
    if d[:, 0].max() < 6.99:
        print(f"PARTIAL: P={p:g} yr stops at log t = {d[:, 0].max():.2f}")
    return d

def draw(curves):
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    for col, d in curves:
        ax.plot(d[:, 0], np.log10(np.maximum(d[:, 1], 1e-30)), color=col, lw=1.5)
    ax.set_xlim(-1, 7)
    ax.set_xlabel(r'$log\ (t/yr)$', fontsize=15)
    ax.set_ylabel(r'$log\ (B_s/B_0)$', fontsize=15)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    fig.tight_layout(rect=(0, 0.05, 1, 1))          # leave a strip under the axes for the watermark
    x1 = ax.get_position().x1
    fig.text(x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR, fontsize=12, style='italic')
    return fig

data = {p: load(p) for p in periods}

fig = draw([(PAL[k], data[p]) for k, p in enumerate(periods) if data[p] is not None])
fig.savefig(f"{outdir}/figA_S{S}_Q0.00_P1-10-100_A01.00_B00.00_K0.925.png", dpi=200)
plt.close(fig)

for k, p in enumerate(periods):
    if data[p] is None:
        continue
    fig = draw([(PAL[k], data[p])])
    out = f"{outdir}/figA_S{S}_Q0.00_P{p:.1E}_A01.00_B00.00_K0.925.png"
    fig.savefig(out, dpi=200)
    print(f"saved {out}   (colour {PAL[k]}, injection every {p:g} yr)")
    plt.show()
    plt.close(fig)
