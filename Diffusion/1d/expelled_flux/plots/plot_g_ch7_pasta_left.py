import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import MultipleLocator

X0, FWHM, A = 0.926484, 0.006, 9.0       # pasta midpoint; g_expelled = 10 means amplitude 9 (peak g = 10)
YMIN, YMAX = 0.0, 11.0
TITLE, WATERMARK = False, True
FIG_W, FIG_H, LW = 7, 5, 0.9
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
    'xtick.labelsize': 13, 'ytick.labelsize': 13,
})

sr = FWHM / 2.3548
sl = sr * np.sqrt((1 + A) / A)
x = np.linspace(1.0, 0.90, 16001)
gx = x - X0
g = np.where(x >= X0, 1 + A * np.exp(-gx**2 / (2 * sr**2)), (1 + A) * np.exp(-gx**2 / (2 * sl**2)))
lg = np.log10(np.maximum(g, 1e-12))
print(f"peak g = {g.max():.3f} at x = {x[np.argmax(g)]:.4f};  g(0.92) = {np.interp(0.92, x[::-1], g[::-1]):.3f};  g(0.90) = {g[-1]:.2e}")

fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
ax.plot(x, g, 'k', lw=LW)
ax.set_xlim(0.92, 1.0)
ax.set_ylim(YMIN, YMAX)
ax.set_xlabel(r'$x\ (r/R)$', fontsize=15)
ax.set_ylabel(r'$g(x)$', fontsize=15)
ax.xaxis.set_major_locator(MultipleLocator(0.02)); ax.xaxis.set_minor_locator(MultipleLocator(0.01))
ax.yaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_minor_locator(MultipleLocator(0.5))
YLABEL_ROT = 90                 # 0 puts the y numbers back horizontal
ax.tick_params(axis='y', labelrotation=YLABEL_ROT)
plt.setp(ax.get_yticklabels(), va='center')
if TITLE:
    ax.set_title(r'Expelled Flux $g$-Profile', fontsize=14)
fig.tight_layout(rect=(0, 0.05 if WATERMARK else 0, 1, 1))
if WATERMARK:
    fig.text(ax.get_position().x1, 0.012, WM_TEXT, ha='right', va='bottom', color=WM_COLOR, fontsize=12, style='italic')
os.makedirs('output/plots_figs', exist_ok=True)
out = 'output/plots_figs/g_ch7_pasta_x0_0.926484_gexp10_g.png'
fig.savefig(out, dpi=200)
print("saved", out)
plt.show()
