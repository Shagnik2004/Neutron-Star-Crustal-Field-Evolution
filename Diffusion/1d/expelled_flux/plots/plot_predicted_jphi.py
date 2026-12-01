import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

# Parameters, printed for verification against Konar's stated values
x0 = 0.925
xw = 0.006
print(f"g-profile centred at x = {x0}, with a width delta_x = {xw}")

data = np.loadtxt("output/predicted_jphi.dat", skiprows=1)
x, g, Jphi = data[:,0], data[:,1], data[:,2]

fig, axes = plt.subplots(1, 2, figsize=(11, 5))

axes[0].plot(x, g, color='black', lw=0.8)
axes[0].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[0].set_ylabel(r'$g(x)$', fontsize=13)
axes[0].set_title(fr'Predicted $g(x)$, $x_0={x0}$, $\delta x={xw}$', fontsize=12)
axes[0].set_xlim(1.0, 0.90)

axes[1].plot(x, Jphi, color='black', lw=0.8)
axes[1].axhline(0, color='gray', lw=0.5)
axes[1].set_xlabel(r'$x\ (r/R)$', fontsize=13)
axes[1].set_ylabel(r'$J_\phi(x)$ (arb. units)', fontsize=13)
axes[1].set_title(r'Predicted $J_\phi(x)$ from $-(g_{xx}-2g/x^2)$', fontsize=12)
axes[1].set_xlim(1.0, 0.90)

for ax in axes:
    ax.tick_params(direction='in', top=True, right=True)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/predicted_jphi.png", dpi=150)
print("Saved output/predicted_jphi.png")
plt.show()
