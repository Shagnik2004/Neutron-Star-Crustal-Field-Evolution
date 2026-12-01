import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

linestyles = ['-', '--', '-.']
labels = [r'$A=9.5$ (baseline)', r'$A=95$ ($\times10$)', r'$A=950$ ($\times100$)']

for ia, ls, lab in zip(range(1, 4), linestyles, labels):
    data = np.loadtxt(f"output/amp_scaling_{ia}.dat", skiprows=2)
    logt, g_raw, ratio = data[:,0], data[:,1], data[:,2]

    axes[0].plot(logt, np.log10(np.maximum(ratio,1e-30)), color='black', lw=0.8, linestyle=ls, label=lab)
    axes[1].plot(logt, np.log10(g_raw), color='black', lw=0.8, linestyle=ls, label=lab)

axes[0].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[0].set_ylabel(r'$\log\,(g_s/g_{s,0})$', fontsize=13)
axes[0].set_title(r'Normalized (should be amplitude-independent)', fontsize=12)
axes[0].set_xlim(-1, 5)
axes[0].legend(fontsize=9)

axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$\log\,g_s$ (raw)', fontsize=13)
axes[1].set_title(r'Raw surface value (shifts with amplitude)', fontsize=12)
axes[1].set_xlim(-1, 5)
axes[1].legend(fontsize=9)

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/amplitude_scaling.png", dpi=150)
print("Saved output/amplitude_scaling.png")
plt.show()
