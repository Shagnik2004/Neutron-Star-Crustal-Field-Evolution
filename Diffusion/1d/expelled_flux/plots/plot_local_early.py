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

linestyles = ['-', '--', '-.', ':']
n_amp = 4

for ia in range(1, n_amp+1):
    data = np.loadtxt(f"output/local_early_{ia}.dat", skiprows=2)
    with open(f"output/local_early_{ia}.dat") as f:
        header = f.readline()
    amp = float(header.split('=')[-1])
    logt, g_raw, ratio = data[:,0], data[:,1], data[:,2]

    axes[0].plot(logt, g_raw, color='black', lw=0.8, linestyle=linestyles[ia-1],
                 label=f'A = {sci_latex(amp)}')
    axes[1].plot(logt, ratio, color='black', lw=0.8, linestyle=linestyles[ia-1],
                 label=f'A = {sci_latex(amp)}')

axes[0].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[0].set_ylabel(r'$g(x_0,t)$ (raw)', fontsize=13)
axes[0].set_title(r'Local field at $x_0$ (raw)', fontsize=13)
axes[0].set_yscale('log')
axes[0].legend(fontsize=9, loc='lower left')

axes[1].axhline(1.0, color='gray', lw=0.5)
axes[1].set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=13)
axes[1].set_ylabel(r'$g(x_0,t)/g(x_0,0)$', fontsize=13)
axes[1].set_title(r'Local decay fraction (normalized)', fontsize=13)
axes[1].set_ylim(0.7, 1.02)
axes[1].legend(fontsize=9, loc='lower left')

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/local_early.png", dpi=150)
print("Saved output/local_early.png")
plt.show()
