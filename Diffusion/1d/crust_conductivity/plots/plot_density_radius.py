import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/density_profile_1p4Msun.dat", skiprows=1)
r = data[:, 0]
rho = data[:, 1]

fig, ax = plt.subplots(figsize=(7, 5.5))
ax.plot(r, np.log10(rho), color='black', lw=0.8)

ax.set_xlabel(r'$r\ (\mathrm{km})$', fontsize=15)
ax.set_ylabel(r'$\log\,\rho\ (\mathrm{g\,cm^{-3}})$', fontsize=15)

ax.set_xlim(0, r.max())
ax.set_ylim(rho[rho>0].min()*0 + np.log10(rho.min())-0.5, np.log10(rho.max())+0.5)

ax.xaxis.set_major_locator(ticker.MultipleLocator(2))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(1))
ax.yaxis.set_major_locator(ticker.MultipleLocator(2))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(1))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Density Profile ($1.4\,M_\odot$, AkmalPR EOS)', fontsize=13)

plt.tight_layout()
plt.savefig("output/density_radius_final.png", dpi=150)
print("Saved output/density_radius_final.png")
plt.show()
