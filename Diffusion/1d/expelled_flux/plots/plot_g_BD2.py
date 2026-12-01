import os
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import AutoMinorLocator

NPTS = 151                         # as in the Fortran (nmax = igrid = 151)
CENTRES = [0.94, 0.96, 0.98]       # xm1: centre of the crustal step
ROOT2_EXPELLED_REMOVED = True      # expelled flux: exp(-u^2/(2 w^2)) instead of exp(-u^2/w^2)
ROOT2_CRUST_REMOVED = True         # same for the crustal step
X0_CH7, FWHM_CH7, GPK = 0.926484, 0.006, 10.0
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

def stokes_bd(xm1, k_exp, k_crust, npts=NPTS):
    """stokes_bd; k = 1 reproduces the subroutine exactly, k = 2 removes the root 2 (exp(-u^2/(k w^2)))."""
    xs, xc, xm2, gw1, gw2, xl1, xl2 = 1.0, 0.92, 0.925, 0.006, 0.0025, 0.90, 0.94
    dx = (xs - xc) / (npts - 1)
    x = xc + dx * np.arange(npts)
    term = dx * np.exp(-(xm1 - x)**2 / (k_crust * gw1**2))       # normalisation constant cancels below
    t1 = np.where(x > xl1, np.cumsum(term), 0.0)
    t1 = t1 / t1.max()
    t2 = np.where((x > xl1) & (x < xl2), np.exp(-(xm2 - x)**2 / (k_exp * gw2**2)), 0.0)
    t2 = 10.0 * t2 / t2.max()
    return x, t1 + t2

def g_ch7(x, gpk=GPK, x0=X0_CH7, fwhm=FWHM_CH7):
    A = gpk - 1.0
    sig_r = fwhm / 2.3548
    sig_l = sig_r * np.sqrt((1 + A) / A)
    gx = x - x0
    return np.where(x >= x0, 1 + A * np.exp(-gx**2 / (2 * sig_r**2)), (1 + A) * np.exp(-gx**2 / (2 * sig_l**2)))

ke = 2.0 if ROOT2_EXPELLED_REMOVED else 1.0
kc = 2.0 if ROOT2_CRUST_REMOVED else 1.0
x_s = stokes_bd(0.94, ke, kc)[0]
sets = {
    'noroot2': [stokes_bd(c, ke, kc)[1] for c in CENTRES] + [g_ch7(x_s)],
    'exact':   [stokes_bd(c, 1.0, 1.0)[1] for c in CENTRES] + [g_ch7(x_s)],
}
names = [f'xm1_{c:.3f}' for c in CENTRES] + ['ch7_original']
labels = [f'BD step at {c}' for c in CENTRES] + ['original ch7 profile']
cm = plt.get_cmap(CMAP)
PAL = [matplotlib.colors.to_hex(cm(v)) for v in np.linspace(*CMAP_RANGE, 4)]

print(f"\nexpelled-flux FWHM: exact subroutine {2*np.sqrt(np.log(2))*0.0025:.4f}   without root 2 {2.3548*0.0025:.4f}")
print("\n profile                 version     peak g   g(0.92)   dip min (0.93-step)")
for key in ('noroot2', 'exact'):
    for k, lab in enumerate(labels):
        g = sets[key][k]
        hi = CENTRES[k] if k < 3 else 0.96
        m = (x_s > 0.93) & (x_s < hi)
        d = f"{g[m].min():8.4f} at x = {x_s[m][np.argmin(g[m])]:.4f}"
        print(f"  {lab:22s} {key:9s} {g.max():8.3f} {g[0]:8.3f}   {d}")
print("colour key:", "; ".join(f"{PAL[k]} = {labels[k]}" for k in range(4)))

os.makedirs('output/plots_figs', exist_ok=True)
def draw(curves):
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    for col, g in curves:
        ax.plot(x_s, g, color=col, lw=LW)
    ax.set_xlim(0.92, 1.0)
    ax.set_ylim(0, 11)
    ax.set_xlabel(r'$x$', fontsize=15)
    ax.set_ylabel(r'$g$', fontsize=15)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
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
print("exact-subroutine versions saved as output/plots_figs/g_BD_exact_*.png (not shown)")
