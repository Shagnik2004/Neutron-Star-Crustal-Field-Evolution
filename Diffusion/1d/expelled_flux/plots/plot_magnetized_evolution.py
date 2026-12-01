import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(9, 6.5))
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]

for ic in range(1, 4):
    data = np.loadtxt(f"output/magnetized_evolution_{ic}.dat", skiprows=2)
    with open(f"output/magnetized_evolution_{ic}.dat") as f:
        header = f.readline()
    log_gmax = float(header.split('=')[-1])
    logt, ratio = data[:,0], data[:,1]
    logratio = np.where(ratio > 1e-30, np.log10(ratio), -30)
    peak_idx = np.argmax(logratio)
    ax.plot(logt, logratio, color='black', lw=0.8, linestyle=linestyles[ic-1],
             label=fr'$\log(g_{{max}})={log_gmax:.0f}$, peak at $\log t={logt[peak_idx]:.2f}$')

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\left(g_s(t)/g_s(0)\right)$', fontsize=14)
ax.set_xlim(-1, 9)
ax.set_title(r'g Profile Evolution with Magnetized Conductivity', fontsize=13)
ax.legend(fontsize=9, loc='lower left')

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/magnetized_evolution.png", dpi=150)
print("Saved output/magnetized_evolution.png")
plt.show()
