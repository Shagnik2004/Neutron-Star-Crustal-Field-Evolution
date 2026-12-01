import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))

data = np.loadtxt("output/repeated_injection_surface.dat", skiprows=1)
logt, g_raw, ratio = data[:,0], data[:,1], data[:,2]
mask = logt > -50   # drop the t=0 sentinel row
logratio = np.where(ratio[mask] > 1e-30, np.log10(ratio[mask]), -30)

ax.plot(logt[mask], logratio, color='black', lw=0.9)
ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'Surface Field Evolution: Repeated Injection Every 100 yr', fontsize=13)
ax.set_xlim(logt[mask].min(), 5)

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/repeated_injection_Bs.png", dpi=150)
print("Saved output/repeated_injection_Bs.png")
plt.show()
