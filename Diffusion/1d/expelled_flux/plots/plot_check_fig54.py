import os
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'
cols = ['#0b2c5f', '#1f6fb2', '#1596a0', '#2fae7c', '#6aa84f']
b98 = "output/ns1d_S0_N2000_Q0.00_I0_P0.0E+00_A00.00_B01.00_K0.980"
b934 = "output/ns1d_S0_N2000_Q0.00_I0_P0.0E+00_A00.00_B01.00_K0.934"
b934s1 = "output/ns1d_S1_N2000_Q0.00_I0_P0.0E+00_A00.00_B01.00_K0.934"

def profiles(base, xlim, title):
    d0 = np.loadtxt(base + "_init.dat")
    g0 = d0[:, 1].max()
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(d0[:, 0], np.log10(np.maximum(d0[:, 1]/g0, 1e-30)), 'k', lw=1.0, label='t = 0')
    for k, lt in enumerate([1, 3, 5, 7, 9], 1):
        f = f"{base}_snap{k}.dat"
        if os.path.exists(f):
            d = np.loadtxt(f)
            ax.plot(d[:, 0], np.log10(np.maximum(d[:, 1]/g0, 1e-30)), color=cols[k-1], lw=1.0,
                    label=rf'$\log t={lt}$')
    ax.set_xlim(*xlim)
    ax.set_ylim(-2.2, 0.2)
    ax.set_xlabel('x (r/R)', fontsize=12)
    ax.set_ylabel(r'$\log\,g(x)/g_{plateau}$', fontsize=12)
    ax.set_title(title, fontsize=11)
    ax.tick_params(which='both', direction='in', top=True, right=True)
    ax.legend(fontsize=8)
    fig.tight_layout()

profiles(b98, (1.0, 0.94), r'Check vs Fig 5.4: centre $x=0.98$, $Q=0$, $\sigma$ unreduced, no injection')
profiles(b934, (1.0, 0.90), r'Centre $x=0.934$, $Q=0$, $\sigma$ unreduced, no injection')

fig, ax = plt.subplots(figsize=(7, 5))
for b, c, ls, lab in [(b98, cols[0], '-', r'$x_0=0.98$, $\sigma$ unreduced (cf. curve 5)'),
                      (b934, cols[2], '-', r'$x_0=0.934$, $\sigma$ unreduced'),
                      (b934s1, cols[4], '--', r'$x_0=0.934$, $\sigma$ reduced $1000\times$')]:
    if os.path.exists(b + ".dat"):
        d = np.loadtxt(b + ".dat")
        ax.plot(d[:, 0], np.log10(np.maximum(d[:, 1], 1e-30)), color=c, ls=ls, lw=1.0, label=lab)
ax.set_xlim(-1, 9)
ax.set_ylim(-2.2, 0.2)
ax.set_xlabel(r'$\log_{10}\,(t/\mathrm{yr})$', fontsize=12)
ax.set_ylabel(r'$\log_{10}\,(B_s/B_0)$', fontsize=12)
ax.set_title(r'Check vs Fig 5.6: $Q=0$, no injection', fontsize=11)
ax.tick_params(which='both', direction='in', top=True, right=True)
ax.legend(fontsize=8)
fig.tight_layout()
plt.show()
