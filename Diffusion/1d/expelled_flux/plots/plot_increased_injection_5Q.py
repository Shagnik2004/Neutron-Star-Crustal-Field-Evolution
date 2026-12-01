import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
labels = [r'$Q=0.0$', r'$Q=0.1$', r'$Q=0.2$', r'$Q=0.3$', r'$Q=0.4$']

for ic in range(1, 6):
    data = np.loadtxt(f"output/increased_injection_gmax{ic}.dat", skiprows=2)
    logt, ratio = data[:,0], data[:,1]
    mask = logt > -50
    logratio = np.where(ratio[mask] > 1e-30, np.log10(ratio[mask]), -30)
    ax.plot(logt[mask], logratio, color='black', lw=0.9, linestyle=linestyles[ic-1], label=labels[ic-1])

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'Increased Injection (100x), $\log(g_{max})=1$, 5 $Q$ Values', fontsize=12)
ax.set_xlim(-1, 9)
ax.legend(fontsize=11)

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/increased_injection_5Q.png", dpi=150)
print("Saved output/increased_injection_5Q.png")
plt.show()
