import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

def sci_latex(val):
    exp = int(np.floor(np.log10(val)))
    mant = val / 10**exp
    return fr'{mant:.2f}\times10^{{{exp}}}'

meta = np.loadtxt("output/expelled_meta_gprofile.dat")
rho_anchor, thickness_km = meta[0], meta[1]

data = np.loadtxt("output/expelled_gprofile.dat", skiprows=1)
x = data[:, 0]
logg = data[:, 2]

fig, ax = plt.subplots(figsize=(7, 5.5))
ax.plot(x, logg, color='black', lw=0.8)

ax.set_xlabel(r'$r/R$', fontsize=15)
ax.set_ylabel(r'$\log\,(g/g_0)$', fontsize=15)

ax.set_xlim(0.9, 1.0)
ax.set_ylim(-2, 0.2)

ax.xaxis.set_major_locator(ticker.MultipleLocator(0.02))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(0.01))
ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(0.1))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Initial $g$-profile, expelled flux' + '\n' +
             fr'anchored at $\rho\approx{sci_latex(rho_anchor)}\ \mathrm{{g\,cm^{{-3}}}}$, crust thickness $={thickness_km:.3f}$ km',
             fontsize=11)

plt.tight_layout()
plt.savefig("output/expelled_gprofile.png", dpi=150)
print("Saved output/expelled_gprofile.png")
plt.show()
