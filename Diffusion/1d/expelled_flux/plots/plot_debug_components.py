import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/debug_components.dat", skiprows=1)
x, g_bg, bump, g_total = data[:,0], data[:,1], data[:,2], data[:,3]

fig, ax = plt.subplots(figsize=(8, 6))
ax.plot(x, np.log10(np.maximum(g_bg,1e-30)), 'k--', lw=0.8, label='background (S-curve)')
ax.plot(x, np.log10(np.maximum(g_total,1e-30)), 'k-', lw=1.0, label='total (background+bump)')
ax.axhline(0, color='gray', lw=0.5)
ax.set_xlabel(r'$x\ (r/R)$', fontsize=13)
ax.set_ylabel(r'$\log\,g(x)$', fontsize=13)
ax.set_xlim(1.0, x.min())
ax.set_ylim(-3, 1.2)
ax.legend(fontsize=10)
ax.tick_params(direction='in', top=True, right=True)
plt.tight_layout()
plt.savefig("output/debug_components.png", dpi=150)
print("Saved output/debug_components.png")
plt.show()
