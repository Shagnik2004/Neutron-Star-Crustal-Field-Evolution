import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

Q_values = [0.0, 0.01, 0.02, 0.10]
linestyles = ['-', '--', '-.', ':']

fig, ax = plt.subplots(figsize=(8, 6))

for idx, Qval in enumerate(Q_values):
    data = np.loadtxt(f"output/pasta_1d_final_par_Q{Qval:.2f}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    log_ratio = np.where(ratio > 1e-30, np.log10(ratio), -30)
    ax.plot(logt, log_ratio, color='black', lw=1.0, linestyle=linestyles[idx], label=rf'$Q={Qval}$')

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'1D: Pasta-only $\sigma$ Reduced $1000\times$, Injection Every 1 yr until $10^5$ yr (partial run)', fontsize=11)
ax.legend(fontsize=11)
ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/pasta_1d_final_4Q_partial.png", dpi=150)
print("Saved output/pasta_1d_final_4Q_partial.png")
plt.show()
