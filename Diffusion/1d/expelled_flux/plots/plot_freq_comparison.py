import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 3, figsize=(17, 5.5), sharey=True)
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
Q_labels = [r'$Q=0.0$', r'$Q=0.1$', r'$Q=0.2$', r'$Q=0.3$', r'$Q=0.4$']
freqs = ['1yr', '5yr', '10yr']
titles = [r'Injection Every 1 yr', r'Injection Every 5 yr', r'Injection Every 10 yr']

for i, (freq, title) in enumerate(zip(freqs, titles)):
    ax = axes[i]
    for iQ in range(1, 6):
        data = np.loadtxt(f"output/freq_{freq}_gmax{iQ}.dat", skiprows=2)
        logt, ratio = data[:,0], data[:,1]
        mask = logt > -50
        logratio = np.where(ratio[mask] > 1e-30, np.log10(ratio[mask]), -30)
        ax.plot(logt[mask], logratio, color='black', lw=0.8, linestyle=linestyles[iQ-1], label=Q_labels[iQ-1])
    ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
    if i == 0:
        ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=13)
    ax.set_title(title, fontsize=12)
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
axes[0].legend(fontsize=8, loc='lower left')

plt.suptitle(r'Full Injection, $x_0=0.925$, Stopping at $t=10^5$ yr', fontsize=13)
plt.tight_layout()
plt.savefig("output/freq_comparison.png", dpi=150)
print("Saved output/freq_comparison.png")
plt.show()
