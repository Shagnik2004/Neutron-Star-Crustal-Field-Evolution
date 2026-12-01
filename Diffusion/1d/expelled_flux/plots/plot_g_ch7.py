import os
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import AutoMinorLocator

X0, FWHM = 0.926484, 0.006
LOGG = [1.0, 2.0, 3.0]                  # g_expelled = 10, 100, 1000
XLIM = (0.92, 1.0)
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

def g_ch7(x, amp, x0=X0, fwhm=FWHM):
    """g_profile_expelled_ch7: 1 + Gaussian on the outer side, (1+amp)*Gaussian falling to 0 on the inner side."""
    sig_r = fwhm / 2.3548
    sig_l = sig_r * np.sqrt((1 + amp) / amp)
    gx = x - x0
    return np.where(x >= x0, 1 + amp * np.exp(-gx**2 / (2 * sig_r**2)),
                    (1 + amp) * np.exp(-gx**2 / (2 * sig_l**2)))

x = np.linspace(0.90, 1.0, 20001)
cm = plt.get_cmap(CMAP)
PAL = [matplotlib.colors.to_hex(cm(v)) for v in np.linspace(*CMAP_RANGE, len(LOGG))]
os.makedirs('output/plots_figs', exist_ok=True)

print("\n g_expelled   peak g   g(0.92)   g(0.93)   g(0.95)   g(1.0)")
for k, lg in enumerate(LOGG):
    amp = 10.0**lg - 1.0
    g = g_ch7(x, amp)
    f = lambda v: float(g[int(np.argmin(abs(x - v)))])
    print(f"  {10**lg:7g}   {g.max():8.2f}  {f(0.92):8.3f}  {f(0.93):8.3f}  {f(0.95):8.3f}  {f(1.0):7.3f}")
print("colour key:", "; ".join(f"{PAL[k]} = g_expelled {10**LOGG[k]:g}" for k in range(len(LOGG))))

for k, lg in enumerate(LOGG):
    amp = 10.0**lg - 1.0
    g = g_ch7(x, amp)
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.plot(x, g, color=PAL[k], lw=LW)
    ax.set_xlim(*XLIM)
    ax.set_ylim(0, g.max() * 1.08)
    ax.set_xlabel(r'$x$', fontsize=15)
    ax.set_ylabel(r'$g$', fontsize=15)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.text(ax.get_position().x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR,
             fontsize=12, style='italic')
    out = f'output/plots_figs/g_ch7_x0_0.926484_gexp{10**lg:g}.png'
    fig.savefig(out, dpi=200)
    print("saved", out)
    plt.show()
    plt.close(fig)
