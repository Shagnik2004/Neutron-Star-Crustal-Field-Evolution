import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

def sci_latex(val):
    exp = int(np.floor(np.log10(val)))
    mant = val / 10**exp
    return fr'{mant:.2f}\times10^{{{exp}}}'

meta = np.loadtxt("output/expelled_meta_Q.dat")
rho_anchor, thickness_km = meta[0], meta[1]

fig, ax = plt.subplots(figsize=(7.5, 6))

linestyles = ['-', '--', '-.', ':']
labels = [r'$Q=0.001$', r'$Q=0.003$', r'$Q=0.01$', r'$Q=0.03$']

for iQ in range(1, 5):
    data = np.loadtxt(f"output/expelled_Q{iQ}.dat", skiprows=1)
    logt = data[:, 0]
    B = data[:, 1]
    logB = np.log10(np.maximum(B, 1e-30))
    ax.plot(logt, logB, color='black', lw=0.6, linestyle=linestyles[iQ-1], label=labels[iQ-1])

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=15)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=15)

ax.set_xlim(6, 10.5)
ax.set_ylim(-10, 0.3)

ax.xaxis.set_major_locator(ticker.MultipleLocator(1))
ax.yaxis.set_major_locator(ticker.MultipleLocator(2))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(0.5))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelright=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Surface Field Decay, Expelled Flux' + '\n' +
             fr'anchored at $\rho\approx{sci_latex(rho_anchor)}\ \mathrm{{g\,cm^{{-3}}}}$, crust thickness $={thickness_km:.3f}$ km',
             fontsize=11)
ax.legend(fontsize=13, loc='lower left', framealpha=0.9, borderpad=1.2, labelspacing=0.8, handlelength=3)

plt.tight_layout()
plt.savefig("output/expelled_Q_sweep.png", dpi=150)
print("Saved output/expelled_Q_sweep.png")
plt.show()
