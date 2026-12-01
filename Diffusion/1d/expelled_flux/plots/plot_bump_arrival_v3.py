import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

n_amp = 8
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)), (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1))]

for ia in range(1, n_amp+1):
    data = np.loadtxt(f"output/bump_arrival_v3_{ia}.dat", skiprows=2)
    with open(f"output/bump_arrival_v3_{ia}.dat") as f:
        header = f.readline()
    amp = float(header.split('=')[-1])
    logt, g_raw = data[:,0], data[:,1]
    logg = np.where(g_raw > 1e-30, np.log10(g_raw), -30)
    lab = fr'$A={amp:.1e}$'
    axes[0].plot(logt, logg, color='black', lw=0.7, linestyle=linestyles[ia-1], label=lab)
    axes[1].plot(logt, logg, color='black', lw=0.7, linestyle=linestyles[ia-1], label=lab)

axes[0].axvline(5, color='gray', lw=0.6, linestyle=':')
axes[0].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[0].set_ylabel(r'$\log\,g_s$ (raw)', fontsize=13)
axes[0].set_title(r'Full range, 7-decade amplitude sweep', fontsize=12)
axes[0].set_xlim(4, 10)
axes[0].legend(fontsize=7, loc='lower left', ncol=2)

axes[1].axvline(5, color='gray', lw=0.6, linestyle=':')
axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$\log\,g_s$ (raw)', fontsize=13)
axes[1].set_title(r'Zoomed to early time', fontsize=12)
axes[1].set_xlim(4, 10)
axes[1].legend(fontsize=7, loc='lower left', ncol=2)

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/bump_arrival_v3.png", dpi=150)
print("Saved output/bump_arrival_v3.png")
plt.show()
