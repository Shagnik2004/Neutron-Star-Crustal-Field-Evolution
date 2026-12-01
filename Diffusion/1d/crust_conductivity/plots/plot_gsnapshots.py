import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from itertools import cycle

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(7.5, 6))

linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)),
              (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (5, 2, 1, 2))]

for isnap in range(1, 10):
    data = np.loadtxt(f"output/gsnap_{isnap}.dat", skiprows=1)
    with open(f"output/gsnap_{isnap}.dat") as f:
        header = f.readline()
    t_yr = float(header.split('=')[-1])
    x = data[:, 0]
    logg = data[:, 2]
    ax.plot(x, logg, color='black', lw=0.7, linestyle=linestyles[isnap-1],
             label=fr'$t=10^{{{int(round(np.log10(t_yr)))}}}$ yr')

ax.set_xlabel(r'$x\ (r/R)$', fontsize=15)
ax.set_ylabel(r'$\log\,g(x)$', fontsize=15)

ax.set_xlim(1.0, 0.94)
ax.set_ylim(-2, 0.3)

ax.xaxis.set_major_locator(ticker.MultipleLocator(0.02))
ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(0.1))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Pure Ohmic Diffusion of $g(x)$, $\rho_c=10^{11}\,\mathrm{g\,cm^{-3}}$', fontsize=12)
ax.legend(fontsize=8, loc='lower left', ncol=2, framealpha=0.9)

plt.tight_layout()
plt.savefig("output/gsnapshots_reproduction.png", dpi=150)
print("Saved output/gsnapshots_reproduction.png")
plt.show()
