import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/sigma_along_profile.dat", skiprows=1)

log10rho = data[:, 1]
s0 = data[:, 3]
s1 = data[:, 4]
s2 = data[:, 5]

order = np.argsort(log10rho)
log10rho = log10rho[order]
s0, s1, s2 = s0[order], s1[order], s2[order]

fig, ax = plt.subplots(figsize=(7, 6))

ax.plot(log10rho, np.log10(s0), color='black', lw=0.5, linestyle='-')
ax.plot(log10rho, np.log10(s1), color='black', lw=1.1, linestyle='--')
ax.plot(log10rho, np.log10(s2), color='black', lw=1.0, linestyle='-.')

ax.set_xlabel(r'$\log\,\rho$', fontsize=15)
ax.set_ylabel(r'$\log\,\sigma$', fontsize=15)

ax.set_xlim(6, log10rho.max())
ax.set_ylim(22, 33)

ax.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax.yaxis.set_major_locator(ticker.MultipleLocator(5))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(1))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/fig2_20_reproduction.png", dpi=150)
print("Saved output/fig2_20_reproduction.png")
plt.show()
