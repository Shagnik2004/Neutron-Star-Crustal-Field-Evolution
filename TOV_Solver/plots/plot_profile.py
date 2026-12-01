import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("output/density_profile_1p4Msun.dat")

r_km = data[:, 0]
log_rho = data[:, 2]

fig, ax = plt.subplots(figsize=(7.5, 5.5))
ax.plot(r_km, log_rho, color='black', lw=1)

ax.set_xlabel('r (km)', fontsize=12)
ax.set_ylabel(r'$\log_{10}\rho(r)$', fontsize=12)
ax.set_title(r'Density Profile, $M = 1.4\,M_\odot$ (AkmalPR EOS)', fontsize=12)
ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig("output/density_profile_1p4Msun.png", dpi=150)
print("Saved plot to output/density_profile_1p4Msun.png")
plt.show()
