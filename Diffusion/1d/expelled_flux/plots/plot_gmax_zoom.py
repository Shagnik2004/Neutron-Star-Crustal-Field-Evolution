import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))
linestyles = ['-', '--', '-.']
labels = [r'$\log(g_{max})=1.0$', r'$\log(g_{max})=1.5$', r'$\log(g_{max})=2.0$']

for ic, ls, lab in zip(range(1, 4), linestyles, labels):
    data = np.loadtxt(f"output/gmax_refined_{ic}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    logratio = np.log10(ratio)
    ax.plot(logt, logratio, color='black', lw=1.2, linestyle=ls, marker='o', markersize=3, label=lab)

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\left(g_s(t)/g_s(0)\right)$', fontsize=14)
ax.set_xlim(4.8, 5.0)
ax.set_ylim(-0.0174, -0.0164)
ax.set_title(r'Zoom: separation genuinely appears near $t=10^5$ yr', fontsize=12)
ax.legend(fontsize=11, loc='lower left')
ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/gmax_zoom.png", dpi=150)
print("Saved output/gmax_zoom.png")
plt.show()
