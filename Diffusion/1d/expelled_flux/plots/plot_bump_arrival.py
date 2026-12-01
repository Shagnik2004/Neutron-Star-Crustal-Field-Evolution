import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
labels = [r'$A=9.5$', r'$A=95$ ($\times10$)', r'$A=950$ ($\times100$)',
          r'$A=9500$ ($\times1000$)', r'$A=95000$ ($\times10000$)']

for ia, ls, lab in zip(range(1, 6), linestyles, labels):
    data = np.loadtxt(f"output/bump_arrival_{ia}.dat", skiprows=2)
    logt, g_raw = data[:,0], data[:,1]
    axes[0].plot(logt, np.log10(g_raw), color='black', lw=0.8, linestyle=ls, label=lab)
    axes[1].plot(logt, np.log10(g_raw), color='black', lw=0.8, linestyle=ls, label=lab)

axes[0].axvline(5, color='gray', lw=0.6, linestyle=':')
axes[0].text(5.1, np.log10(9.5)+0.3, r'$t=10^5$ yr', fontsize=9, color='gray')
axes[0].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[0].set_ylabel(r'$\log\,g_s$ (raw)', fontsize=13)
axes[0].set_title(r'Full range: divergence emerges late', fontsize=12)
axes[0].set_xlim(-1, 9)
axes[0].legend(fontsize=8, loc='lower left')

axes[1].axvline(5, color='gray', lw=0.6, linestyle=':')
axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$\log\,g_s$ (raw)', fontsize=13)
axes[1].set_title(r'Zoomed to early time', fontsize=12)
axes[1].set_xlim(-1, 5)
axes[1].legend(fontsize=8, loc='lower left')

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/bump_arrival.png", dpi=150)
print("Saved output/bump_arrival.png")
plt.show()
