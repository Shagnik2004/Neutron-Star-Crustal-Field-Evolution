import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

def sci_latex(val):
    exp = int(np.floor(np.log10(val)))
    mant = val / 10**exp
    if abs(mant - 1.0) < 0.05:
        return fr'$10^{{{exp}}}$'
    return fr'${mant:.1f}\times10^{{{exp}}}$'

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

linestyles_spatial = ['-', '--', '-.', ':', (0, (3, 1, 1, 1))]
for isnap in range(1, 6):
    data = np.loadtxt(f"output/gprofile_amplified_snap_{isnap}.dat", skiprows=1)
    with open(f"output/gprofile_amplified_snap_{isnap}.dat") as f:
        header = f.readline()
    t_yr = float(header.split('=')[-1])
    x, g = data[:,0], data[:,1]
    logg = np.where(g > 1e-30, np.log10(g), -30)
    axes[0].plot(x, logg, color='black', lw=0.7, linestyle=linestyles_spatial[isnap-1],
                 label=fr't = {sci_latex(t_yr)} yr')
axes[0].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[0].set_ylabel(r'$\log\,g(x)$', fontsize=13)
axes[0].set_title(r'Spatial $g$-profile ($A=9500$)', fontsize=13)
axes[0].set_xlim(1.0, 0.90)
axes[0].set_ylim(-5, 5)
axes[0].legend(fontsize=9, loc='upper left', framealpha=0.9)

n_amp = 8
linestyles = ['-', '--', '-.', ':', (0, (3, 1, 1, 1)), (0, (5, 1)), (0, (1, 1)), (0, (3, 1, 1, 1, 1, 1))]
for ia in range(1, n_amp+1):
    data = np.loadtxt(f"output/bump_arrival_v3_{ia}.dat", skiprows=2)
    with open(f"output/bump_arrival_v3_{ia}.dat") as f:
        header = f.readline()
    amp = float(header.split('=')[-1])
    logt, g_raw = data[:,0], data[:,1]
    logg = np.where(g_raw > 1e-30, np.log10(g_raw), -30)
    axes[1].plot(logt, logg, color='black', lw=0.6, linestyle=linestyles[ia-1],
                 label=fr'A = {sci_latex(amp)}')
axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$\log\,g_s$ (raw)', fontsize=13)
axes[1].set_title(r'Surface Field Evolution', fontsize=13)
axes[1].set_xlim(4, 11)
axes[1].set_ylim(-3, 7.5)
axes[1].legend(fontsize=8, loc='lower left', ncol=2, framealpha=0.9)

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/side_by_side.png", dpi=150)
print("Saved output/side_by_side.png")
plt.show()
