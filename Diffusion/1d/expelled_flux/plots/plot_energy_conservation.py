import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/energy_conservation.dat", skiprows=1)
logt, energy, ratio = data[:,0], data[:,1], data[:,2]

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

axes[0].plot(logt, np.log10(energy), color='black', lw=0.9)
axes[0].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[0].set_ylabel(r'$\log\,E_{total}$ (arb. units)', fontsize=13)
axes[0].set_title(r'Total Magnetic Energy: strictly decreasing', fontsize=12)

axes[1].plot(logt, np.log10(np.maximum(ratio,1e-30)), color='black', lw=0.9)
axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$\log\left(g_s(t)/g_s(0)\right)$', fontsize=13)
axes[1].set_title(r'Surface Value: rises locally', fontsize=12)

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/energy_conservation.png", dpi=150)
print("Saved output/energy_conservation.png")
plt.show()
