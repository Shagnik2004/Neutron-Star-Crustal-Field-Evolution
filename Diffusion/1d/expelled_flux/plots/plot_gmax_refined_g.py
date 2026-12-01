import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))
linestyles = ['-', '--', '-.']
labels = [r'$\log(g_{max})=1.0$', r'$\log(g_{max})=1.5$', r'$\log(g_{max})=2.0$']

finals = []
for ic in range(1, 4):
    data = np.loadtxt(f"output/gmax_refined_{ic}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    logratio = np.where(ratio > 1e-30, np.log10(ratio), -30)
    ax.plot(logt, logratio, color='black', lw=0.9, linestyle=linestyles[ic-1], label=labels[ic-1])
    finals.append(logratio[-1])

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\left(g_s(t)/g_s(0)\right)$', fontsize=14)
ax.set_xlim(-1, 5)
ax.set_title(r'g Profile Evolution', fontsize=13)
ax.legend(fontsize=11, loc='lower left')
ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

table_text = "Final values at $t=10^5$ yr:\n"
for lab, f in zip(labels, finals):
    table_text += f"{lab}:  {f:.6f}\n"
table_text += f"max difference: {max(finals)-min(finals):.2e}"

ax.text(0.98, 0.5, table_text, transform=ax.transAxes, fontsize=9,
        verticalalignment='center', horizontalalignment='right',
        bbox=dict(boxstyle='round', facecolor='white', edgecolor='black', linewidth=0.6))

plt.tight_layout()
plt.savefig("output/gmax_refined_g.png", dpi=150)
print("Saved output/gmax_refined_g.png")
plt.show()
