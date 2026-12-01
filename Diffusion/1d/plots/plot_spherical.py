import numpy as np
import matplotlib.pyplot as plt
import glob
import re

snap_files = sorted(glob.glob("output/snapshot_sph_t*.dat"),
                     key=lambda f: int(re.search(r'snapshot_sph_t(\d+)\.dat', f).group(1)))

fig, ax = plt.subplots(figsize=(8, 5.5))
cmap = plt.cm.viridis(np.linspace(0, 1, len(snap_files)))

for i, fname in enumerate(snap_files):
    with open(fname) as f:
        header = f.readline()
    t_val = float(header.split('=')[-1])

    data = np.loadtxt(fname, skiprows=1)
    r = data[:, 0]
    u_num = data[:, 1]
    u_exact = data[:, 2]

    ax.plot(r, u_num, color=cmap[i], lw=1.5, label=f't = {t_val:.4f}')
    ax.plot(r, u_exact, color='black', lw=0.8, ls='--',
             label='analytic' if i == 0 else None)

ax.set_xlabel('r [km]', fontsize=12)
ax.set_ylabel('u(r,t)', fontsize=12)
ax.set_title('Spherical Shell Diffusion (crust geometry, R=10km, thickness=1km)\nD=0.1 (placeholder)', fontsize=12)
ax.legend(fontsize=8, ncol=2)
ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("output/spherical_snapshots.png", dpi=150)
print("Saved output/spherical_snapshots.png")
plt.show()
