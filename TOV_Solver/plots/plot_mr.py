import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/mass_radius.dat")
R_km   = data[:, 1]
M_sun  = data[:, 2]
extrap = data[:, 4].astype(bool)
real_mask = ~extrap
R_real = R_km[real_mask]
M_real = M_sun[real_mask]
dM = np.diff(M_real)
stable_start = 0
for i in range(len(dM)):
    if dM[i] > 0:
        stable_start = i
        break
M_stable = M_real[stable_start:]
R_stable = R_real[stable_start:]
idx_max = np.argmax(M_stable)

fig, ax = plt.subplots(figsize=(7.5, 5.5))
ax.plot(M_stable, R_stable, color='black', lw=1.0)
ax.plot(M_stable[idx_max], R_stable[idx_max], 'o', color='black', ms=6,
        markerfacecolor='white', zorder=3)
ax.annotate(
    f'$M_{{max}}$ = {M_stable[idx_max]:.3f} $M_\\odot$',
    xy=(M_stable[idx_max], R_stable[idx_max]),
    xytext=(M_stable[idx_max]-0.5, R_stable[idx_max]+1.5),
    fontsize=9,
    arrowprops=dict(arrowstyle='->', color='black', lw=0.8)
)

ax.set_xlabel(r'Mass $[M_\odot]$', fontsize=14)
ax.set_ylabel(r'Radius $[\mathrm{km}]$', fontsize=14)
ax.set_title(r'Neutron Star Mass-Radius Relation (AkmalPR EOS, TOV)', fontsize=13)
ax.set_ylim(8, 17)

ax.xaxis.set_major_locator(ticker.MultipleLocator(0.5))
ax.xaxis.set_minor_locator(ticker.MultipleLocator(0.1))
ax.yaxis.set_major_locator(ticker.MultipleLocator(1))
ax.yaxis.set_minor_locator(ticker.MultipleLocator(0.5))

ax.tick_params(axis='both', which='both', direction='in',
                top=True, right=True, labelsize=11)
ax.tick_params(which='major', length=7, width=0.8)
ax.tick_params(which='minor', length=4, width=0.6)

for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/mass_radius_curve.png", dpi=150)
print("Saved plot to output/mass_radius_curve.png")
plt.show()
