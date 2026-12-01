import numpy as np
import matplotlib.pyplot as plt
import glob
import re

# ---------------- Snapshot profiles: numeric vs analytic ----------------
snap_files = sorted(glob.glob("output/snapshot_t*.dat"),
                     key=lambda f: int(re.search(r'snapshot_t(\d+)\.dat', f).group(1)))

fig1, ax1 = plt.subplots(figsize=(8, 5.5))
cmap = plt.cm.viridis(np.linspace(0, 1, len(snap_files)))

for i, fname in enumerate(snap_files):
    with open(fname) as f:
        header = f.readline()
    t_val = float(header.split('=')[-1])

    data = np.loadtxt(fname, skiprows=1)
    x = data[:, 0]
    u_num = data[:, 1]
    u_exact = data[:, 2]

    ax1.plot(x, u_num, color=cmap[i], lw=1.5, label=f't = {t_val:.1f}')
    ax1.plot(x, u_exact, color='black', lw=0.8, ls='--',
              label='analytic' if i == 0 else None)

ax1.set_xlim(-50, 50)
ax1.set_xlabel('x', fontsize=12)
ax1.set_ylabel('u(x,t)', fontsize=12)
ax1.set_title('1D Diffusion of a Gaussian', fontsize=12)
ax1.legend(fontsize=8, ncol=2)
ax1.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("output/diffusion_snapshots.png", dpi=150)
print("Saved output/diffusion_snapshots.png")

# ---------------- Diagnostics: mass conservation + variance growth ----------------
diag = np.loadtxt("output/diagnostics.dat")
t = diag[:, 0]
mass = diag[:, 1]
var_num = diag[:, 2]
var_exact = diag[:, 3]

fig2, axes = plt.subplots(1, 2, figsize=(12, 5))

axes[0].plot(t, mass, color='blue', lw=1)
axes[0].axhline(1.0, color='gray', lw=0.5, ls='--')
axes[0].set_xlabel('t', fontsize=12)
axes[0].set_ylabel('Total mass', fontsize=12)
axes[0].set_title('Mass Conservation', fontsize=12)
axes[0].grid(alpha=0.3)

axes[1].plot(t, var_num, color='blue', lw=2, label='numeric')
axes[1].plot(t, var_exact, color='red', lw=1, ls='--', label='exact ($\\sigma_0^2+2Dt$)')
axes[1].set_xlabel('t', fontsize=12)
axes[1].set_ylabel(r'Variance $\langle x^2 \rangle$', fontsize=12)
axes[1].set_title('Variance Growth', fontsize=12)
axes[1].legend(fontsize=9)
axes[1].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("output/diffusion_diagnostics.png", dpi=150)
print("Saved output/diffusion_diagnostics.png")

plt.show()
