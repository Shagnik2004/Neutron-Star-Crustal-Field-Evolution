import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/gprofile.dat", skiprows=1)
x = data[:, 0]
logg = data[:, 2]

fig, ax = plt.subplots(figsize=(7, 5.5))
ax.plot(x, logg, color='black', lw=0.8)

ax.set_xlabel(r'$x\ (r/R)$', fontsize=15)
ax.set_ylabel(r'$\log\,g(x)$', fontsize=15)

ax.set_xlim(1.0, x.min())
ax.set_ylim(-4, 0.3)

ax.xaxis.set_major_locator(ticker.MultipleLocator(0.02))
ax.yaxis.set_major_locator(ticker.MultipleLocator(1))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(0.2))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelright=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Initial $g$-profile ($x_m=0.981$, $\delta x=0.006$)', fontsize=13)

plt.tight_layout()
plt.savefig("output/gprofile_final.png", dpi=150)
print("Saved output/gprofile_final.png")
plt.show()
