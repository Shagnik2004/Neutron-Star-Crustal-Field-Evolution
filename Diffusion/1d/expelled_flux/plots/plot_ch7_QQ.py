import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 2, figsize=(13, 6))

linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)),
              (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (5, 2, 1, 2))]

titles = [r'Fig 7.3 reproduction, $Q=0.1$', r'Fig 7.4 reproduction, $Q=0.2$']

for iQ, ax in zip([1, 2], axes):
    all_logg = []
    for isnap in range(1, 10):
        data = np.loadtxt(f"output/ch7_Q{iQ}_snap_{isnap}.dat", skiprows=1)
        x, g = data[:, 0], data[:, 1]
        logg = np.where(g > 1e-30, np.log10(g), -99)
        all_logg.append(logg)
        ax.plot(x, logg, color='black', lw=0.6, linestyle=linestyles[isnap-1], label=fr'$t=10^{{{isnap-2 if isnap>1 else 1}}}$ yr')

    ax.set_xlabel(r'$x\ (r/R)$', fontsize=13)
    ax.set_ylabel(r'$\log\,g(x)$', fontsize=13)
    ax.set_xlim(1.0, 0.90)

    ylims = [(-2, 1.1), (-4, 1.1)]
    ax.set_ylim(*ylims[iQ-1])

    ax.set_title(titles[iQ-1], fontsize=12)
    ax.legend(fontsize=7, loc='lower left', ncol=2, framealpha=0.9)
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/ch7_QQ.png", dpi=150)
print("Saved output/ch7_QQ.png")
plt.show()
