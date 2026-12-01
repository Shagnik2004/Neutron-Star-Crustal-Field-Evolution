import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/solve_g_from_jphi.dat", skiprows=1)
x, g, Jphi = data[:,0], data[:,1], data[:,2]

fig, axes = plt.subplots(1, 2, figsize=(11, 5))

axes[0].plot(x, g, color='black', lw=0.8)
axes[0].axhline(0, color='gray', lw=0.5)
axes[0].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[0].set_ylabel(r'$g(x)$ (unnormalized)', fontsize=13)
axes[0].set_title(r'Solved $g(x)$ from assumed $J_\phi$', fontsize=12)
axes[0].set_xlim(1.0, 0.90)

Jmax = np.max(np.abs(Jphi))
axes[1].plot(x, Jphi/Jmax, color='black', lw=0.8)
axes[1].axhline(0, color='gray', lw=0.5)
axes[1].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[1].set_ylabel(r'$J_\phi/J_{max}$ (assumed input)', fontsize=13)
axes[1].set_title(r'Assumed $J_\phi$', fontsize=12)
axes[1].set_xlim(1.0, 0.90)

for ax in axes:
    ax.tick_params(direction='in', top=True, right=True)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/solve_g_from_jphi.png", dpi=150)
print("Saved output/solve_g_from_jphi.png")
plt.show()
