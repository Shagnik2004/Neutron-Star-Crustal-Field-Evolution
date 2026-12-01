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

fig, ax = plt.subplots(figsize=(8, 6))
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
labels = [r'$Q=0.0$', r'$Q=0.1$', r'$Q=0.2$', r'$Q=0.3$', r'$Q=0.4$']

for iQ in range(1, 6):
    data = np.loadtxt(f"output/sigma_reduced_pasta_1000x_gmax{iQ}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    mask = logt > -50
    logt, ratio = logt[mask], ratio[mask]
    logt, ratio = truncate_at_noise_floor(logt, ratio)
    logratio = np.where(ratio > 1e-30, np.log10(ratio), np.nan)
    ax.plot(logt, logratio, color='black', lw=0.9, linestyle=linestyles[iQ-1], label=labels[iQ-1])

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'Pasta-only $\sigma$ Reduced $1000\times$, Injection Every 10 yr, $x_0=0.926484$', fontsize=12)
ax.legend(fontsize=11)

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/sigma_pasta_1000x.png", dpi=150)
print("Saved output/sigma_pasta_1000x.png")
plt.show()
