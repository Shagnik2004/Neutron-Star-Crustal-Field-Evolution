import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/pasta_1d_injweek_Q0.1.dat", skiprows=2)
logt, ratio = data[:,0], data[:,1]
log_ratio = np.where(ratio > 1e-30, np.log10(ratio), -30)

fig, ax = plt.subplots(figsize=(8, 6))
ax.plot(logt, log_ratio, color='black', lw=1.2)
ax.axvline(2, color='red', linestyle=':', lw=1, label='injection cutoff (100 yr)')

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'1D: Pasta-only $\sigma$ Reduced $1000\times$, Injection Every Week until $100$ yr, $Q=0.1$', fontsize=11)
ax.legend(fontsize=10)
ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/pasta_1d_injweek.png", dpi=150)
print("Saved output/pasta_1d_injweek.png")
plt.show()
