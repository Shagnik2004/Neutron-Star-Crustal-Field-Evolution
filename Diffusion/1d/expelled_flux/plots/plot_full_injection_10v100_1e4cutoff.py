import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 2, figsize=(13, 6))
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
labels = [r'$Q=0.0$', r'$Q=0.1$', r'$Q=0.2$', r'$Q=0.3$', r'$Q=0.4$']

for ic in range(1, 6):
    data = np.loadtxt(f"output/full_injection_10yr_gmax{ic}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    mask = logt > -50
    logratio = np.where(ratio[mask] > 1e-30, np.log10(ratio[mask]), -30)
    axes[0].plot(logt[mask], logratio, color='black', lw=0.9, linestyle=linestyles[ic-1], label=labels[ic-1])

axes[0].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[0].set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=13)
axes[0].set_title(r'Injection Every 10 yr', fontsize=12)
axes[0].legend(fontsize=9)

for ic in range(1, 6):
    data = np.loadtxt(f"output/full_injection_100yr_gmax{ic}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    mask = logt > -50
    logratio = np.where(ratio[mask] > 1e-30, np.log10(ratio[mask]), -30)
    axes[1].plot(logt[mask], logratio, color='black', lw=0.9, linestyle=linestyles[ic-1], label=labels[ic-1])

axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=13)
axes[1].set_title(r'Injection Every 100 yr', fontsize=12)
axes[1].legend(fontsize=9)

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.suptitle(r'Full Injection, $x_0=0.925$, Stopping at $t=10^4$ yr', fontsize=13)
plt.tight_layout()
plt.savefig("output/full_injection_10v100_1e4cutoff.png", dpi=150)
print("Saved output/full_injection_10v100_1e4cutoff.png")
plt.show()
