import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import MultipleLocator

X0, FWHM, A = 0.926484, 0.006, 9.0       # pasta midpoint; g_expelled = 10 means amplitude 9 (peak g = 10)
TITLES, WATERMARK = True, True
FIG_W, FIG_H, LW = 11, 5, 0.9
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
    'axes.linewidth': 0.8, 'axes.grid': False,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'xtick.major.size': 6, 'ytick.major.size': 6, 'xtick.minor.size': 3, 'ytick.minor.size': 3,
    'xtick.labelsize': 12, 'ytick.labelsize': 12,
})

sr = FWHM / 2.3548
sl = sr * np.sqrt((1 + A) / A)
x = np.linspace(1.0, 0.90, 16001)
gx = x - X0
g = np.where(x >= X0, 1 + A * np.exp(-gx**2 / (2 * sr**2)), (1 + A) * np.exp(-gx**2 / (2 * sl**2)))
lg = np.log10(np.maximum(g, 1e-12))
J = -(np.gradient(np.gradient(g, x), x) - 2 * g / x**2)
J = J / J.max()

i2 = np.where((x < X0) & (lg <= -2))[0][0]
ip = int(np.argmax(J))
print(f"peak log g = {lg.max():.3f} at x = {x[np.argmax(g)]:.4f};  log g reaches -2 on the inner side at x = {x[i2]:.4f}")
print(f"J peak at x = {x[ip]:.4f}")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(FIG_W, FIG_H))
a1.plot(x, lg, 'k', lw=LW)
a1.set_xlim(1.0, 0.90); a1.set_ylim(-2.0, 1.1)
a1.set_xlabel(r'$x\ (r/R)$', fontsize=13); a1.set_ylabel(r'$\log\ g(x)$', fontsize=13)
a1.xaxis.set_major_locator(MultipleLocator(0.02)); a1.xaxis.set_minor_locator(MultipleLocator(0.01))
a1.yaxis.set_major_locator(MultipleLocator(0.5)); a1.yaxis.set_minor_locator(MultipleLocator(0.1))
a2.plot(x, J, 'k', lw=LW)
a2.axhline(0, color='0.6', lw=0.6)
a2.set_xlim(1.0, 0.91); a2.set_ylim(-0.5, 1.1)
a2.set_xlabel(r'$x\ (r/R)$', fontsize=13); a2.set_ylabel(r'$J(x)_\phi/J_{max}$', fontsize=13)
a2.xaxis.set_major_locator(MultipleLocator(0.02)); a2.xaxis.set_minor_locator(MultipleLocator(0.01))
a2.yaxis.set_major_locator(MultipleLocator(0.2)); a2.yaxis.set_minor_locator(MultipleLocator(0.05))
if TITLES:
    a1.set_title(r'Expelled Flux $g$-Profile', fontsize=13)
    a2.set_title(r'Radial dependence of Current ($\phi$ component)', fontsize=13)
fig.tight_layout(rect=(0, 0.05 if WATERMARK else 0, 1, 1))
if WATERMARK:
    fig.text(a2.get_position().x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR, fontsize=12, style='italic')
os.makedirs('output/plots_figs', exist_ok=True)
out = 'output/plots_figs/g_ch7_pasta_x0_0.926484_gexp10_thesis_format.png'
fig.savefig(out, dpi=200)
print("saved", out)
plt.show()
