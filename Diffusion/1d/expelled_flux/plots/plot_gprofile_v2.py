import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
linestyles = ['-', '--', '-.']
labels = [r'$\log(g_{max})=1.0$', r'$\log(g_{max})=1.5$', r'$\log(g_{max})=2.0$']

for ic in range(1, 4):
    data = np.loadtxt(f"output/gprofile_v2_{ic}.dat", skiprows=2)
    x, g, Jphi = data[:,0], data[:,1], data[:,2]
    logg = np.where(g > 1e-30, np.log10(g), -30)
    Jmax = np.max(np.abs(Jphi))
    axes[0].plot(x, logg, color='black', lw=0.8, linestyle=linestyles[ic-1], label=labels[ic-1])
    axes[1].plot(x, Jphi/Jmax, color='black', lw=0.8, linestyle=linestyles[ic-1], label=labels[ic-1])

axes[0].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[0].set_ylabel(r'$\log\,g(x)$', fontsize=13)
axes[0].set_xlim(1.0, 0.90)
axes[0].set_ylim(-0.5, 2.25)
axes[0].set_title(r'$g$-Profile, Ver2 (width=0.0025)', fontsize=12)
axes[0].legend(fontsize=9)

axes[1].axhline(0, color='gray', lw=0.5)
axes[1].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[1].set_ylabel(r'$J(x)_\phi/J_{max}$', fontsize=13)
axes[1].set_xlim(1.0, 0.90)
axes[1].set_title(r'$J_\phi$ Profile, Ver2 (width=0.0025)', fontsize=12)
axes[1].legend(fontsize=9)

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=10)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/gprofile_v2.png", dpi=150)
print("Saved output/gprofile_v2.png")
plt.show()
