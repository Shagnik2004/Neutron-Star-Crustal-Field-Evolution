import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/ch7_analytic_form.dat", skiprows=1)
x, g, logg, Jphi = data[:,0], data[:,1], data[:,2], data[:,3]

fig, axes = plt.subplots(1, 2, figsize=(11, 5))

axes[0].plot(x, logg, color='black', lw=0.8)
axes[0].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[0].set_ylabel(r'$\log\,g(x)$', fontsize=13)
axes[0].set_title(r'Ch.7 $g$-profile ($x_0=0.925$, $\delta x=0.006$)', fontsize=12)
axes[0].set_xlim(1.0, 0.90)
axes[0].set_ylim(-2, 1.2)
axes[0].xaxis.set_major_locator(ticker.MultipleLocator(0.02))
axes[0].yaxis.set_major_locator(ticker.MultipleLocator(0.5))

Jmax = np.max(np.abs(Jphi))
axes[1].plot(x, Jphi/Jmax, color='black', lw=0.8)
axes[1].axhline(0, color='gray', lw=0.5)
axes[1].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[1].set_ylabel(r'$J(x)_\phi / J_{max}$', fontsize=13)
axes[1].set_title(r'Ch.7 $J_\phi$ (predicted from $g$)', fontsize=12)
axes[1].set_xlim(1.0, 0.90)
axes[1].set_ylim(-1.2, 1.2)
axes[1].xaxis.set_major_locator(ticker.MultipleLocator(0.02))

for ax in axes:
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/ch7_analytic_form.png", dpi=150)
print("Saved output/ch7_analytic_form.png")
plt.show()
