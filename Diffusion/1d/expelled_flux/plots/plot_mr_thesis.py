import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans', 'Helvetica', 'Arial'],
    'mathtext.fontset': 'dejavusans', 'mathtext.default': 'it',
    'axes.linewidth': 0.8, 'axes.grid': False,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'xtick.major.size': 6, 'ytick.major.size': 6, 'xtick.minor.size': 3, 'ytick.minor.size': 3,
})
d = np.atleast_2d(np.loadtxt(os.path.expanduser("~/Fortran/TOV_Solver/output/mass_radius.dat"), comments='#'))
print("columns in file:", d.shape[1], "   rows:", len(d))
print("rho_c [g/cm^3]    R [km]      M [Msun]   (every 15th raw row)")
for row in d[::15]:
    print(f"  {row[0]:.3e}   {row[1]:10.3f}   {row[2]:8.4f}")

bad = (d[:, 0] < 1e14) | (d[:, 1] > 30)
print(f"\nremoved {int(bad.sum())} rows (rho_c < 1e14 or R > 30 km); their rho_c range: "
      f"{d[bad, 0].min():.2e} to {d[bad, 0].max():.2e}" if bad.any() else "\nremoved 0 rows")
d = d[~bad]
d = d[np.argsort(d[:, 0])]
rho_c, R, M = d[:, 0], d[:, 1], d[:, 2]
extrap = d[:, 4] > 0.5 if d.shape[1] > 4 else np.zeros(len(d), bool)

i_max = int(np.argmax(M))
print(f"M_max = {M[i_max]:.4f} Msun at R = {R[i_max]:.3f} km, rho_c = {rho_c[i_max]:.3e}")
o = np.argsort(M[:i_max + 1])
if M[:i_max + 1].min() <= 1.4 <= M[i_max]:
    print(f"R at M = 1.4 Msun on the stable branch = {np.interp(1.4, M[:i_max+1][o], R[:i_max+1][o]):.4f} km (profile: 11.3376 km)")

fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.plot(R[~extrap], M[~extrap], color='k', lw=0.8)
if extrap.any():
    ax.plot(R[extrap], M[extrap], color='k', lw=0.8, ls=':')
ax.plot([R[i_max]], [M[i_max]], 'k+', ms=9, mew=0.8)
ax.plot([11.3376], [1.4], 'ko', ms=4, mfc='none', mew=0.8)
ax.annotate(r'$M_{max}$', (R[i_max], M[i_max]), textcoords='offset points', xytext=(6, 4), fontsize=9)
ax.annotate(r'$1.4\ M_\odot$', (11.3376, 1.4), textcoords='offset points', xytext=(6, -12), fontsize=9)
ax.set_xlim(R.min() - 0.4, R.max() + 0.4)
ax.set_ylim(0, M.max() * 1.08)
ax.set_xlabel(r'$R\ (km)$', fontsize=12)
ax.set_ylabel(r'$M\ (M_\odot)$', fontsize=12)
ax.xaxis.set_minor_locator(AutoMinorLocator())
ax.yaxis.set_minor_locator(AutoMinorLocator())
fig.tight_layout()
os.makedirs("output/plots_eos", exist_ok=True)
fig.savefig("output/plots_eos/M_vs_R_relation.png", dpi=150)
print("saved output/plots_eos/M_vs_R_relation.png")
plt.show()
