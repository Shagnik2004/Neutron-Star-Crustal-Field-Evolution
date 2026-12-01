import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/g_surface_decay.dat", skiprows=1)
logt = data[:, 0]
B = data[:, 1]

log_B = np.log10(B)

fig, ax = plt.subplots(figsize=(7, 5.5))
ax.plot(logt, log_B, color='black', lw=1.0)

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=15)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=15)

ax.set_xlim(-1, 9)
ax.set_ylim(-2, 0)

ax.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(0.1))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/gdecay_reproduction.png", dpi=150)
print("Saved output/gdecay_reproduction.png")
plt.show()
