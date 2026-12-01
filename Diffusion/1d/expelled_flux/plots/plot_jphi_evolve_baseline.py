import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)),
              (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (5, 2, 1, 2))]

for isnap in range(1, 10):
    data = np.loadtxt(f"output/jphi_evolve_baseline_snap_{isnap}.dat", skiprows=1)
    with open(f"output/jphi_evolve_baseline_snap_{isnap}.dat") as f:
        header = f.readline()
    t_yr = float(header.split('=')[-1])
    x, Jphi = data[:,0], data[:,1]
    Jmax = np.max(np.abs(Jphi))
    ax.plot(x, Jphi/Jmax, color='black', lw=0.6, linestyle=linestyles[isnap-1],
             label=fr'$t=10^{{{int(round(np.log10(max(t_yr,1))))}}}$ yr')

ax.axhline(0, color='gray', lw=0.5)
ax.set_xlabel(r'$x\ (r/R)$', fontsize=14)
ax.set_ylabel(r'$J(x)_\phi/J_{max}$ (per snapshot)', fontsize=14)
ax.set_xlim(1.0, 0.90)
ax.set_title(r'$J_\phi$ Profile Evolution', fontsize=13)
ax.legend(fontsize=7, loc='lower left', ncol=2)

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/jphi_evolve_baseline.png", dpi=150)
print("Saved output/jphi_evolve_baseline.png")
plt.show()
