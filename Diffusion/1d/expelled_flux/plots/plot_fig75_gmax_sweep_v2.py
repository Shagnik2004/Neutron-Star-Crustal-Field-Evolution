import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 3, figsize=(17, 5.5), sharey=True)
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
Q_labels = [r'$Q=0.0$', r'$Q=0.1$', r'$Q=0.2$', r'$Q=0.3$', r'$Q=0.4$']
gmax_labels = [r'$\log(g_{max})=1.0$', r'$\log(g_{max})=1.5$', r'$\log(g_{max})=2.0$']

for ig in range(1, 4):
    ax = axes[ig-1]
    for iQ in range(1, 6):
        data = np.loadtxt(f"output/fig75_gmax_v2_{ig}_Q{iQ}.dat", skiprows=2)
        logt, ratio = data[:,0], data[:,1]
        logratio = np.where(ratio > 1e-30, np.log10(ratio), -30)
        ax.plot(logt, logratio, color='black', lw=0.8, linestyle=linestyles[iQ-1], label=Q_labels[iQ-1])

        # mark the actual turning point: where the curve stops
        # declining and starts rising
        min_idx = np.argmin(logratio)
        ax.axvline(logt[min_idx], color='darkred', lw=0.8, linestyle=':')

    ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
    if ig == 1:
        ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=13)
    ax.set_xlim(5.5, 9)
    ax.set_ylim(-4, 1)
    ax.yaxis.set_major_locator(ticker.MultipleLocator(1))
    ax.set_title(gmax_labels[ig-1], fontsize=12)
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
axes[0].legend(fontsize=9, loc='lower left')

plt.tight_layout()
plt.savefig("output/fig75_gmax_sweep_v2.png", dpi=150)
print("Saved output/fig75_gmax_sweep_v2.png")
plt.show()
