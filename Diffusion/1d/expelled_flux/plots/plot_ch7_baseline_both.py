import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 2, figsize=(13, 6))

linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)),
              (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (5, 2, 1, 2))]
for isnap in range(1, 10):
    data = np.loadtxt(f"output/gprofile_evolve_baseline_snap_{isnap}.dat", skiprows=1)
    with open(f"output/gprofile_evolve_baseline_snap_{isnap}.dat") as f:
        header = f.readline()
    t_yr = float(header.split('=')[-1])
    x, g = data[:,0], data[:,1]
    logg = np.where(g > 1e-30, np.log10(g), -30)
    axes[0].plot(x, logg, color='black', lw=0.6, linestyle=linestyles[isnap-1],
                 label=fr'$t=10^{{{int(round(np.log10(max(t_yr,1))))}}}$ yr')
axes[0].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[0].set_ylabel(r'$\log\,g(x)$', fontsize=13)
axes[0].set_xlim(1.0, 0.85)
axes[0].set_title(r'g-Profile Evolution (baseline)', fontsize=12)
axes[0].legend(fontsize=7, loc='lower left', ncol=2)

data2 = np.loadtxt("output/field_evolve_baseline.dat", skiprows=1)
logt, ratio = data2[:,0], data2[:,1]
logratio = np.where(ratio > 1e-30, np.log10(ratio), -30)
axes[1].plot(logt, logratio, color='black', lw=0.9)
axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=13)
axes[1].set_title(r'Surface Field Evolution, Fig 7.5', fontsize=12)

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/ch7_baseline_both.png", dpi=150)
print("Saved output/ch7_baseline_both.png")
plt.show()
