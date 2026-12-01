import numpy as np
import matplotlib.pyplot as plt

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

fig, ax = plt.subplots(figsize=(8, 6))

data = np.loadtxt("output/repeated_injection_adaptive_Q1.dat", skiprows=2)
logt, ratio = data[:,0], data[:,1]
logratio = np.where(ratio > 1e-30, np.log10(ratio), -30)
ax.plot(logt, logratio, color='black', lw=0.9, label=r'$Q=0.1$')

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'Repeated Injection Every 100 yr, Full $10^9$ yr Range', fontsize=13)
ax.legend(fontsize=11)

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/repeated_injection_adaptive_test.png", dpi=150)
print("Saved output/repeated_injection_adaptive_test.png")
plt.show()
