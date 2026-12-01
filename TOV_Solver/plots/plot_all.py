import numpy as np
import matplotlib.pyplot as plt

# ---------------- Mass-Radius plot ----------------
data = np.loadtxt("output/mass_radius.dat")

rho_c  = data[:, 0]
R_km   = data[:, 1]
M_sun  = data[:, 2]
extrap = data[:, 4].astype(bool)

real_mask = ~extrap
R_real = R_km[real_mask]
M_real = M_sun[real_mask]
rho_real = rho_c[real_mask]

dM = np.diff(M_real)
stable_start = 0
for i in range(len(dM)):
    if dM[i] > 0:
        stable_start = i
        break

# Stop at M_max -- everything past it is a second, higher-density
# unstable branch (dM/drho_c < 0 again), not physically real either.
idx_max_local = np.argmax(M_real[stable_start:])
idx_max_global = stable_start + idx_max_local

M_stable = M_real[stable_start:idx_max_global+1]
R_stable = R_real[stable_start:idx_max_global+1]
rho_stable = rho_real[stable_start:idx_max_global+1]

idx_max = np.argmax(M_stable)   # now just the last point

fig1, ax1 = plt.subplots(figsize=(7.5, 5.5))
ax1.plot(M_stable, R_stable, color='blue', lw=1)
ax1.plot(M_stable[idx_max], R_stable[idx_max], 'o', color='red', ms=8, zorder=3)
ax1.annotate(
    f'$M_{{max}}$ = {M_stable[idx_max]:.3f} $M_\\odot$\nR = {R_stable[idx_max]:.2f} km',
    xy=(M_stable[idx_max], R_stable[idx_max]),
    xytext=(M_stable[idx_max]-0.5, R_stable[idx_max]+1.5),
    fontsize=9, arrowprops=dict(arrowstyle='->')
)
ax1.set_xlabel(r'Mass [$M_\odot$]', fontsize=12)
ax1.set_ylabel(r'Radius [km]', fontsize=12)
ax1.set_title('Neutron Star Mass-Radius Relation (AkmalPR EOS, TOV)', fontsize=12)
ax1.set_ylim(8, 15)
ax1.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("output/mass_radius_curve.png", dpi=150)
print("Saved output/mass_radius_curve.png")

# ---------------- Density profile plot ----------------
prof = np.loadtxt("output/density_profile_1p4Msun.dat")
r_km = prof[:, 0]
log_rho = prof[:, 2]

fig2, ax2 = plt.subplots(figsize=(7.5, 5.5))
ax2.plot(r_km, log_rho, color='black', lw=1)
ax2.set_xlabel('r (km)', fontsize=12)
ax2.set_ylabel(r'$\log_{10}\rho(r)$', fontsize=12)
ax2.set_title(r'Density Profile, $M = 1.4\,M_\odot$ (AkmalPR EOS)', fontsize=12)
ax2.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("output/density_profile_1p4Msun.png", dpi=150)
print("Saved output/density_profile_1p4Msun.png")

plt.show()
