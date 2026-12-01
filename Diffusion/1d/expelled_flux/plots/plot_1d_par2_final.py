import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

Q_values = [0.0, 0.01, 0.02, 0.10]
linestyles = ['-', '--', '-.', ':']

# Plot 1: Q=0.1 anchor comparison (pasta vs shallow)
fig1, ax1 = plt.subplots(figsize=(8, 6))
d_pasta = np.loadtxt("output/pasta_1d_par2_Q0.10_x0_0.93.dat", skiprows=2)
d_shallow = np.loadtxt("output/pasta_1d_par2_Q0.10_x0_0.96.dat", skiprows=2)
ax1.plot(d_pasta[:,0], np.log10(np.maximum(d_pasta[:,1],1e-30)), color='gray', lw=1.0, linestyle='--', label=r'$x_0=0.926484$ (pasta)')
ax1.plot(d_shallow[:,0], np.log10(np.maximum(d_shallow[:,1],1e-30)), color='black', lw=1.2, label=r'$x_0=0.96$ (shallower)')
ax1.axvline(4, color='red', linestyle=':', lw=1, label='injection cutoff (1e4 yr)')
ax1.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax1.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax1.set_title(r'1D: Anchor Depth Comparison, $Q=0.1$', fontsize=12)
ax1.legend(fontsize=10)
ax1.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
plt.tight_layout()
plt.savefig("output/pasta_1d_anchor_comparison_Q01.png", dpi=150)
print("Saved output/pasta_1d_anchor_comparison_Q01.png")

# Plot 2: 4-Q comparison, pasta anchor
fig2, ax2 = plt.subplots(figsize=(8, 6))
for idx, Qval in enumerate(Q_values):
    d = np.loadtxt(f"output/pasta_1d_par2_Q{Qval:.2f}_x0_0.93.dat", skiprows=2)
    ax2.plot(d[:,0], np.log10(np.maximum(d[:,1],1e-30)), color='black', lw=1.0, linestyle=linestyles[idx], label=rf'$Q={Qval}$')
ax2.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax2.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax2.set_title(r'1D: $x_0=0.926484$ (pasta anchor), Injection until $10^4$ yr', fontsize=12)
ax2.legend(fontsize=10)
ax2.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
plt.tight_layout()
plt.savefig("output/pasta_1d_4Q_pasta.png", dpi=150)
print("Saved output/pasta_1d_4Q_pasta.png")

# Plot 3: 4-Q comparison, shallow anchor
fig3, ax3 = plt.subplots(figsize=(8, 6))
for idx, Qval in enumerate(Q_values):
    d = np.loadtxt(f"output/pasta_1d_par2_Q{Qval:.2f}_x0_0.96.dat", skiprows=2)
    ax3.plot(d[:,0], np.log10(np.maximum(d[:,1],1e-30)), color='black', lw=1.0, linestyle=linestyles[idx], label=rf'$Q={Qval}$')
ax3.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax3.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax3.set_title(r'1D: $x_0=0.96$ (shallower anchor), Injection until $10^4$ yr', fontsize=12)
ax3.legend(fontsize=10)
ax3.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
plt.tight_layout()
plt.savefig("output/pasta_1d_4Q_shallow.png", dpi=150)
print("Saved output/pasta_1d_4Q_shallow.png")

plt.show()
