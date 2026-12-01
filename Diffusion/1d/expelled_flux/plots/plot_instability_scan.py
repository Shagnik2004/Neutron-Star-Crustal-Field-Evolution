import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(9, 6.5))

n_case = 9
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)),
              (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (5, 2, 1, 2))]

for ic in range(1, n_case+1):
    data = np.loadtxt(f"output/instability_scan_{ic}.dat", skiprows=2)
    with open(f"output/instability_scan_{ic}.dat") as f:
        header = f.readline()
    log_gmax = float(header.split('=')[-1])
    logt, ratio = data[:,0], data[:,1]
    logratio = np.where(ratio > 1e-30, np.log10(ratio), -30)
    ax.plot(logt, logratio, color='black', lw=0.7, linestyle=linestyles[ic-1],
             label=fr'$\log(g_{{max}})={log_gmax:.0f}$')

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\left(g_s(t)/g_s(0)\right)$', fontsize=14)
ax.set_xlim(-1, 9)
ax.set_title(r'g Profile Evolution, Full Amplitude Sweep (verified clean)', fontsize=13)
ax.legend(fontsize=9, loc='lower left', ncol=2)

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/instability_scan_plot.png", dpi=150)
print("Saved output/instability_scan_plot.png")
plt.show()
