import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

def sci_latex(val):
    exp = int(np.floor(np.log10(val)))
    mant = val / 10**exp
    return fr'{mant:.2f}\times10^{{{exp}}}'

meta = np.loadtxt("output/expelled_meta_gsnap_Q0.dat")
rho_anchor, thickness_km = meta[0], meta[1]

fig, ax = plt.subplots(figsize=(7.5, 6))
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)),
              (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (5, 2, 1, 2))]

for isnap in range(1, 10):
    data = np.loadtxt(f"output/expelled_gsnap_Q0_{isnap}.dat", skiprows=1)
    with open(f"output/expelled_gsnap_Q0_{isnap}.dat") as f:
        header = f.readline()
    t_yr = float(header.split('=')[-1])
    x = data[:, 0]
    logg = data[:, 2]
    ax.plot(x, logg, color='black', lw=0.7, linestyle=linestyles[isnap-1],
             label=fr'$t=10^{{{int(round(np.log10(max(t_yr,1))))}}}$ yr')

ax.set_xlabel(r'$r/R$', fontsize=15)
ax.set_ylabel(r'$\log\,(g/g_0)$', fontsize=15)

ax.set_xlim(1.0, 0.90)
ax.set_ylim(-2, 0.3)

ax.xaxis.set_major_locator(ticker.MultipleLocator(0.02))
ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelsize=12)
ax.tick_params(which='major', length=7, width=0.8)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Expelled Flux: $g(x,t)$ Evolution ($Q=0.0$)' + '\n' +
             fr'anchored at $\rho\approx{sci_latex(rho_anchor)}\ \mathrm{{g\,cm^{{-3}}}}$, crust thickness $={thickness_km:.3f}$ km',
             fontsize=11)
ax.legend(fontsize=8, loc='lower left', ncol=2, framealpha=0.9)

plt.tight_layout()
plt.savefig("output/expelled_gsnapshots_Q0.png", dpi=150)
print("Saved output/expelled_gsnapshots_Q0.png")
plt.show()
