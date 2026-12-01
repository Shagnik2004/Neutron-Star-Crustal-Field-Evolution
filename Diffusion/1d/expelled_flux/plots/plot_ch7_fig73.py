import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))

linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)),
              (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (5, 2, 1, 2))]

all_logg = []
for isnap in range(1, 10):
    data = np.loadtxt(f"output/ch7_fig73_snap_{isnap}.dat", skiprows=1)
    x = data[:, 0]
    g = data[:, 1]
    logg = np.where(g > 1e-30, np.log10(g), -99)
    all_logg.append(logg)
    ax.plot(x, logg, color='black', lw=0.6, linestyle=linestyles[isnap-1])

ax.set_xlabel(r'$x\ (r/R)$', fontsize=14)
ax.set_ylabel(r'$\log\,g(x)$', fontsize=14)
ax.set_xlim(1.0, 0.90)

all_logg = np.concatenate(all_logg)
finite = all_logg[all_logg > -50]
ax.set_ylim(finite.min()-0.2, finite.max()+0.2)

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Ch.7 Fig 7.3 reproduction, $Q=0.1$' + '\n' +
             r'(Note: our $t=10^9$ yr curve shows real decay, not "no discernible' + '\n' +
             r'change" as stated in text -- likely due to an unverified $x_c$ choice)',
             fontsize=10)

plt.tight_layout()
plt.savefig("output/ch7_fig73.png", dpi=150)
print("Saved output/ch7_fig73.png")
plt.show()
