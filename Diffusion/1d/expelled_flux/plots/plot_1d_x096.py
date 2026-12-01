import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data_old = np.loadtxt("output/pasta_1d_inj1e3_Q0.1.dat", skiprows=2)
data_new = np.loadtxt("output/pasta_1d_x096_Q0.1.dat", skiprows=2)

fig, ax = plt.subplots(figsize=(8, 6))
ax.plot(data_old[:,0], np.log10(np.maximum(data_old[:,1], 1e-30)), color='gray', lw=1.0, linestyle='--', label=r'$x_0=0.926484$ (pasta)')
ax.plot(data_new[:,0], np.log10(np.maximum(data_new[:,1], 1e-30)), color='black', lw=1.2, label=r'$x_0=0.96$ (shallower)')
ax.axvline(3, color='red', linestyle=':', lw=1, label='injection cutoff (1e3 yr)')

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'1D: Effect of Anchor Depth, $Q=0.1$, Injection Every 1 yr until $10^3$ yr', fontsize=11)
ax.legend(fontsize=10)
ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/pasta_1d_x096_comparison.png", dpi=150)
print("Saved output/pasta_1d_x096_comparison.png")
plt.show()
