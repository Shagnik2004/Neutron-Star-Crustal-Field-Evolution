import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))

linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
labels = [r'(1) $Q=0.0$', r'(2) $Q=0.1$', r'(3) $Q=0.2$', r'(4) $Q=0.3$', r'(5) $Q=0.4$']

for iQ in range(1, 6):
    data = np.loadtxt(f"output/ch7_fig75_Q{iQ}.dat", skiprows=1)
    logt = data[:, 0]
    g = data[:, 1]
    logg = np.where(g > 1e-30, np.log10(g), -30)
    ax.plot(logt, logg, color='black', lw=0.8, linestyle=linestyles[iQ-1], label=labels[iQ-1])

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_xlim(5.5, 9.1)
ax.set_ylim(-4, 0.4)

ax.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax.yaxis.set_major_locator(ticker.MultipleLocator(2))

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Surface Field Evolution of Expelled Flux', fontsize=13)
ax.legend(fontsize=10, loc='lower left')

plt.tight_layout()
plt.savefig("output/ch7_fig75.png", dpi=150)
print("Saved output/ch7_fig75.png")
plt.show()
