import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

NOISE_FLOOR_FRAC = 1.0e-14

def truncate_at_noise_floor(logt, ratio):
    peak = np.max(np.abs(ratio))
    floor = peak * NOISE_FLOOR_FRAC
    valid = np.abs(ratio) > floor
    if not np.all(valid):
        first_bad = np.argmax(~valid)
        valid[first_bad:] = False
    return logt[valid], ratio[valid]

fig, axes = plt.subplots(1, 2, figsize=(13, 6))
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
labels = [r'$Q=0.0$', r'$Q=0.1$', r'$Q=0.2$', r'$Q=0.3$', r'$Q=0.4$']

for iQ in range(1, 6):
    data = np.loadtxt(f"output/sigma_reduced_10x_gmax{iQ}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    mask = logt > -50
    logt, ratio = logt[mask], ratio[mask]
    logt, ratio = truncate_at_noise_floor(logt, ratio)
    logratio = np.where(ratio > 1e-30, np.log10(ratio), np.nan)
    axes[0].plot(logt, logratio, color='black', lw=0.9, linestyle=linestyles[iQ-1], label=labels[iQ-1])
axes[0].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[0].set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=13)
axes[0].set_title(r'$\sigma$ Reduced $10\times$', fontsize=12)
axes[0].legend(fontsize=9)
axes[0].set_xlim(3, 9)
axes[0].set_ylim(-7, 4)

for iQ in range(1, 6):
    data = np.loadtxt(f"output/sigma_reduced_100x_gmax{iQ}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    mask = logt > -50
    logt, ratio = logt[mask], ratio[mask]
    logt, ratio = truncate_at_noise_floor(logt, ratio)
    logratio = np.where(ratio > 1e-30, np.log10(ratio), np.nan)
    axes[1].plot(logt, logratio, color='black', lw=0.9, linestyle=linestyles[iQ-1], label=labels[iQ-1])
axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=13)
axes[1].set_title(r'$\sigma$ Reduced $100\times$', fontsize=12)
axes[1].legend(fontsize=9)
axes[1].set_xlim(2.5, 9)
axes[1].set_ylim(-7, 4)

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.suptitle(r'Full Injection Every 10 yr, $x_0=0.926484$, Stopping at $t=10^4$ yr', fontsize=13)
plt.tight_layout()
plt.savefig("output/sigma_reduced_comparison.png", dpi=150)
print("Saved output/sigma_reduced_comparison.png")
plt.show()
