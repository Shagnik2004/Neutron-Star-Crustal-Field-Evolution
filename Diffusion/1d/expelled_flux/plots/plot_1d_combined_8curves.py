import re
from io import StringIO
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

def load_fixed(path, skiprows):
    with open(path) as fh:
        lines = fh.readlines()[skiprows:]
    fixed_lines = [re.sub(r'(\d)-(\d{2,3})\b', r'\1E-\2', line) for line in lines]
    return np.loadtxt(StringIO(''.join(fixed_lines)))

Q_values = [0.0, 0.01, 0.02, 0.10]
linestyles = ['-', '--', ':', '-.']

fig, ax = plt.subplots(figsize=(9, 7))

for idx, Qval in enumerate(Q_values):
    d_pasta = load_fixed(f"output/pasta_1d_par2_Q{Qval:.2f}_x0_0.93.dat", skiprows=2)
    ax.plot(d_pasta[:,0], np.log10(np.maximum(d_pasta[:,1],1e-30)),
            color='tab:blue', lw=1.3, linestyle=linestyles[idx],
            label=rf'pasta ($x_0=0.926$), $Q={Qval}$')

    d_shallow = load_fixed(f"output/pasta_1d_par2_Q{Qval:.2f}_x0_0.96.dat", skiprows=2)
    ax.plot(d_shallow[:,0], np.log10(np.maximum(d_shallow[:,1],1e-30)),
            color='tab:orange', lw=1.3, linestyle=linestyles[idx],
            label=rf'shallow ($x_0=0.96$), $Q={Qval}$')

ax.axvline(4, color='gray', linestyle=':', lw=1, label='injection cutoff (1e4 yr)')
ax.set_xlim(2, 12)
ax.set_ylim(-5, 5)

ax.set_xlabel(r'$\log\,(t/\mathrm{yr})$', fontsize=14)
ax.set_ylabel(r'$\log\,(B_s/B_0)$', fontsize=14)
ax.set_title(r'1D: Anchor Depth $\times$ Impurity Comparison, Injection until $10^4$ yr', fontsize=12)
ax.legend(fontsize=8, ncol=2, loc='best')
ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=11)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

plt.tight_layout()
plt.savefig("output/pasta_1d_combined_8curves.png", dpi=150)
print("Saved output/pasta_1d_combined_8curves.png")
plt.show()
