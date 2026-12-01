import os
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import AutoMinorLocator

CENTRES = [0.925, 0.94, 0.96, 0.98]     # crustal-step centre xm1; 0.925 = "original"
NPTS = 151
FIG_W, FIG_H, LW = 7, 6, 1.0            # width x height in inches
CMAP, CMAP_RANGE = 'viridis', (0.10, 0.60)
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
plt.rcParams.update({
    'font.family': 'serif', 'font.serif': [FONT, 'DejaVu Serif'],
    'mathtext.fontset': 'stix', 'mathtext.default': 'it',
    'axes.linewidth': 0.9, 'axes.grid': False,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'xtick.major.size': 7, 'ytick.major.size': 7, 'xtick.minor.size': 3.5, 'ytick.minor.size': 3.5,
    'xtick.labelsize': 13, 'ytick.labelsize': 13,
})

def stokes_bd(xm1, npts=NPTS):
    xs, xc, xm2, gw1, gw2, xl1, xl2 = 1.0, 0.92, 0.925, 0.006, 0.0025, 0.90, 0.94
    dx = (xs - xc) / (npts - 1)
    x = xc + dx * np.arange(npts)
    term = dx * np.exp(-(xm1 - x)**2 / gw1**2) / (gw1 * np.sqrt(np.pi))
    t1 = np.where(x > xl1, np.cumsum(term), 0.0)
    t1 = t1 / t1.max()
    t2 = np.where((x > xl1) & (x < xl2), np.exp(-(xm2 - x)**2 / gw2**2) / (gw2 * np.sqrt(np.pi)), 0.0)
    t2 = 10.0 * t2 / t2.max()
    return x, t1 + t2

cm = plt.get_cmap(CMAP)
PAL = [matplotlib.colors.to_hex(cm(v)) for v in np.linspace(*CMAP_RANGE, len(CENTRES))]
curves = [stokes_bd(c) for c in CENTRES]
print("colour key:", "; ".join(f"{PAL[k]} = step at {CENTRES[k]}" for k in range(len(CENTRES))))

os.makedirs('output/plots_figs', exist_ok=True)
def draw(sel):
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    for k in sel:
        ax.plot(curves[k][0], curves[k][1], color=PAL[k], lw=LW)
    ax.set_xlim(0.92, 1.0)
    ax.set_ylim(0, 11)
    ax.set_xlabel(r'$x$', fontsize=15)
    ax.set_ylabel(r'$g$', fontsize=15)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.text(ax.get_position().x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR,
             fontsize=12, style='italic')
    return fig

fig = draw(range(len(CENTRES)))
fig.savefig('output/plots_figs/g_BD_all_four.png', dpi=200)
plt.close(fig)
for k, c in enumerate(CENTRES):
    fig = draw([k])
    out = f'output/plots_figs/g_BD_xm1_{c:.3f}.png'
    fig.savefig(out, dpi=200)
    print("saved", out)
    plt.show()
    plt.close(fig)
