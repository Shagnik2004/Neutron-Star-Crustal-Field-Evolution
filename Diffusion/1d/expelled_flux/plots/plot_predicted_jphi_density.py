import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data_x = np.loadtxt("output/predicted_jphi.dat", skiprows=1)
data_u = np.loadtxt("output/predicted_jphi_density.dat", skiprows=1)

fig, axes = plt.subplots(1, 2, figsize=(11, 5))

axes[0].plot(data_x[:,0], data_x[:,1], color='black', lw=0.8, linestyle='--', label='Gaussian in x')
axes[0].plot(data_u[:,0], data_u[:,1], color='black', lw=0.8, linestyle='-', label='Gaussian in u (density)')
axes[0].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[0].set_ylabel(r'$g(x)$', fontsize=13)
axes[0].set_title(r'$g(x)$ comparison', fontsize=12)
axes[0].set_xlim(1.0, 0.917)
axes[0].legend(fontsize=9)

Jmax_x = np.max(np.abs(data_x[:,2]))
Jmax_u = np.max(np.abs(data_u[:,2]))
axes[1].plot(data_x[:,0], data_x[:,2]/Jmax_x, color='black', lw=0.8, linestyle='--', label='Gaussian in x')
axes[1].plot(data_u[:,0], data_u[:,2]/Jmax_u, color='black', lw=0.8, linestyle='-', label='Gaussian in u (density)')
axes[1].axhline(0, color='gray', lw=0.5)
axes[1].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[1].set_ylabel(r'$J(x)_\phi / J_{max}$', fontsize=13)
axes[1].set_title(r'Predicted $J_\phi/J_{max}$ comparison', fontsize=12)
axes[1].set_xlim(1.0, 0.917)
axes[1].legend(fontsize=9)

for ax in axes:
    ax.tick_params(direction='in', top=True, right=True)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/predicted_jphi_comparison.png", dpi=150)
print("Saved output/predicted_jphi_comparison.png")
plt.show()
