import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))
linestyles = ['-', '--', '-.']
labels = [r'$\log(g_{max})=1.0$', r'$\log(g_{max})=1.5$', r'$\log(g_{max})=2.0$']

for ic in range(1, 4):
    data = np.loadtxt(f"output/flux_conserving_gmax{ic}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    mask = logt > -50
    ax.set_xlim(-1, 9)
    logratio = np.where(ratio[mask] > 1e-30, np.log10(ratio[mask]), -30)
    ax.plot(logt[mask], logratio, color='black', lw=0.9, linestyle=linestyles[ic-1], label=labels[ic-1])

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'Flux-Conserving Repeated Injection ($10^{-4}$ per 100 yr)', fontsize=12)
ax.legend(fontsize=11)

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/flux_conserving_injection.png", dpi=150)
print("Saved output/flux_conserving_injection.png")
plt.show()
