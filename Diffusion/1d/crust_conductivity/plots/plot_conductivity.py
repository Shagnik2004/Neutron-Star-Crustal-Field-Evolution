import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/rho_sigma.dat", skiprows=1)
rholog, s0, s1, s2 = data[:,0], data[:,1], data[:,2], data[:,3]

fig, ax = plt.subplots(figsize=(7, 6))
ax.plot(rholog, np.log10(s0), color='black', lw=0.5, linestyle='-', label=r'$Q=0$')
ax.plot(rholog, np.log10(s1), color='black', lw=1.0, linestyle='--', label=r'$Q=0.01$')
ax.plot(rholog, np.log10(s2), color='black', lw=1.0, linestyle='-.', label=r'$Q=0.1$')

ax.set_xlabel(r'$\log\,\rho$', fontsize=15)
ax.set_ylabel(r'$\log\,\sigma$', fontsize=15)
ax.set_xlim(6, rholog.max())
ax.set_ylim(22, 33)

ax.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax.yaxis.set_major_locator(ticker.MultipleLocator(5))
ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=12)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Conductivity vs Density (Figure 2.20)', fontsize=13)
ax.legend(fontsize=11)
plt.tight_layout()
plt.savefig("output/rho_sigma.png", dpi=150)
print("Saved output/rho_sigma.png")
plt.show()
