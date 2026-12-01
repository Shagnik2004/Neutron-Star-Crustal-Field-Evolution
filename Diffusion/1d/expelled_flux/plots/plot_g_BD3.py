import os
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import AutoMinorLocator

XMIN = 0.90                        # left edge = core-crust boundary, so the curves reach 0
CENTRES = [0.94, 0.96, 0.98]       # xm1: centre of the crustal step
ROOT2_EXPELLED_REMOVED = True      # exp(-u^2/(2 w^2)) instead of exp(-u^2/w^2)
ROOT2_CRUST_REMOVED = True
X0_CH7, FWHM_CH7, GPK = 0.926484, 0.006, 10.0
YLABEL_ROT = 90                    # y tick numbers read bottom to top, as in the reference images
Y_LABELS_RIGHT = False             # True moves the y numbers to the right side instead
FIG_W, FIG_H, LW = 7, 6, 1.0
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

NPTS = int(round((1.0 - XMIN) / (0.08 / 150))) + 1     # same spacing as the Fortran grid (0.08/150), to within 0.3%
x = np.linspace(XMIN, 1.0, NPTS)
DX = x[1] - x[0]

def stokes_bd(xm1, k_exp, k_crust):
    """stokes_bd on the extended grid; k = 1 is the subroutine exactly, k = 2 removes the root 2."""
    xm2, gw1, gw2, xl1, xl2 = 0.925, 0.006, 0.0025, 0.90, 0.94
    term = DX * np.exp(-(xm1 - x)**2 / (k_crust * gw1**2))
    t1 = np.where(x > xl1, np.cumsum(term), 0.0)
    t1 = t1 / t1.max()
    t2 = np.where((x > xl1) & (x < xl2), np.exp(-(xm2 - x)**2 / (k_exp * gw2**2)), 0.0)
    t2 = GPK * t2 / t2.max()
    return t1 + t2

def g_ch7(gpk=GPK, x0=X0_CH7, fwhm=FWHM_CH7):
    A = gpk - 1.0
    sig_r = fwhm / 2.3548
    sig_l = sig_r * np.sqrt((1 + A) / A)
    gx = x - x0
    return np.where(x >= x0, 1 + A * np.exp(-gx**2 / (2 * sig_r**2)), (1 + A) * np.exp(-gx**2 / (2 * sig_l**2)))

ke = 2.0 if ROOT2_EXPELLED_REMOVED else 1.0
kc = 2.0 if ROOT2_CRUST_REMOVED else 1.0
sets = {'noroot2': [stokes_bd(c, ke, kc) for c in CENTRES] + [g_ch7()],
        'exact':   [stokes_bd(c, 1.0, 1.0) for c in CENTRES] + [g_ch7()]}
names = [f'xm1_{c:.3f}' for c in CENTRES] + ['ch7_original']
labels = [f'BD step at {c}' for c in CENTRES] + ['original ch7 profile']
cm = plt.get_cmap(CMAP)
PAL = [matplotlib.colors.to_hex(cm(v)) for v in np.linspace(*CMAP_RANGE, 4)]

gv = lambda g, v: float(g[int(np.argmin(abs(x - v)))])
print("\n profile                 version     g(0.90)   g(0.915)   g(0.92)   peak")
for key in ('noroot2', 'exact'):
    for k, lab in enumerate(labels):
        g = sets[key][k]
        print(f"  {lab:22s} {key:9s} {gv(g, 0.90):8.4f}  {gv(g, 0.915):8.4f}  {gv(g, 0.92):8.4f}  {g.max():7.3f}")
print("colour key:", "; ".join(f"{PAL[k]} = {labels[k]}" for k in range(4)))

os.makedirs('output/plots_figs', exist_ok=True)
def draw(curves):
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    for col, g in curves:
        ax.plot(x, g, color=col, lw=LW)
    ax.set_xlim(XMIN, 1.0)
    ax.set_ylim(0, 11)
    ax.set_yticks([0, 2, 4, 6, 8, 10])
    ax.set_xlabel(r'$x$', fontsize=15)
    ax.set_ylabel(r'$g$', fontsize=15)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    if Y_LABELS_RIGHT:
        ax.yaxis.tick_right()
        ax.yaxis.set_label_position('right')
    ax.tick_params(axis='y', labelrotation=YLABEL_ROT)
    plt.setp(ax.get_yticklabels(which='both'), va='center')
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.text(ax.get_position().x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR, fontsize=12, style='italic')
    return fig

for key in ('exact', 'noroot2'):
    fig = draw([(PAL[k], sets[key][k]) for k in range(4)])
    fig.savefig(f'output/plots_figs/g_BD_{key}_all_four.png', dpi=200)
    plt.close(fig)
    for k in range(4):
        fig = draw([(PAL[k], sets[key][k])])
        fig.savefig(f'output/plots_figs/g_BD_{key}_{names[k]}.png', dpi=200)
        if key == 'noroot2':
            print("saved", f'output/plots_figs/g_BD_{key}_{names[k]}.png')
            plt.show()
        plt.close(fig)
print("exact-subroutine versions saved as output/plots_figs/g_BD_exact_*.png (not shown); overlays are g_BD_*_all_four.png")
