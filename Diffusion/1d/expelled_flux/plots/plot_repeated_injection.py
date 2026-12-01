import numpy as np
import matplotlib.pyplot as plt
import glob
import re

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

data = np.loadtxt("output/repeated_injection_surface.dat", skiprows=1)
logt, g_raw, ratio = data[:,0], data[:,1], data[:,2]
mask = logt > -50
axes[0].plot(logt[mask], np.log10(ratio[mask]), color='black', lw=0.9)
axes[0].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[0].set_ylabel(r'$\log\left(g_s(t)/g_s(0)\right)$', fontsize=13)
axes[0].set_title(r'Surface: no effect yet from repeated injections', fontsize=11)

snap_files = sorted(glob.glob("output/repeated_injection_snap_t*.dat"))
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)), (0, (5, 1)), (0, (1, 1))]
for i, fname in enumerate(snap_files):
    data2 = np.loadtxt(fname, skiprows=1)
    with open(fname) as f:
        header = f.readline()
    t_yr = float(header.split('=')[-1])
    x, g = data2[:,0], data2[:,1]
    logg = np.where(g > 1e-30, np.log10(g), -30)
    axes[1].plot(x, logg, color='black', lw=0.7, linestyle=linestyles[i % len(linestyles)],
                 label=fr'$t={t_yr:.0f}$ yr')
axes[1].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[1].set_ylabel(r'$\log\,g(x)$', fontsize=13)
axes[1].set_xlim(1.0, 0.90)
axes[1].set_title(r'Local buildup near $x_0$ from repeated injection', fontsize=11)
axes[1].legend(fontsize=8, loc='upper left')

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/repeated_injection.png", dpi=150)
print("Saved output/repeated_injection.png")
plt.show()
