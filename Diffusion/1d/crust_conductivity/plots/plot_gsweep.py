import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(7.5, 6))

linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
labels = [
    r'$10^{13}\ \mathrm{g\,cm^{-3}}$',
    r'$10^{12.5}\ \mathrm{g\,cm^{-3}}$',
    r'$10^{12}\ \mathrm{g\,cm^{-3}}$',
    r'$10^{11.5}\ \mathrm{g\,cm^{-3}}$',
    r'$10^{11}\ \mathrm{g\,cm^{-3}}$',
]

for icurve in range(1, 6):
    data = np.loadtxt(f"output/g_curve_{icurve}.dat", skiprows=1)
    logt = data[:, 0]
    B = data[:, 1]
    logB = np.log10(B)
    ax.plot(logt, logB, color='black', lw=0.6, linestyle=linestyles[icurve-1],
             label=labels[icurve-1])

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=15)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=15)

ax.set_xlim(-1, 9)
ax.set_ylim(-2, 0.3)

ax.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(0.1))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelright=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Surface Field Decay (Pure Diffusion)', fontsize=13)
ax.legend(fontsize=9, loc='lower left', framealpha=0.9)

plt.tight_layout()
plt.savefig("output/gsweep_reproduction.png", dpi=150)
print("Saved output/gsweep_reproduction.png")
plt.show()
