import os
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'
Qs = [0.0, 0.01, 0.05, 0.10, 0.20]
colors = dict(zip(Qs, ['#0b2c5f', '#1f6fb2', '#1596a0', '#2fae7c', '#6aa84f']))
styles = {0.0: '-', 0.01: '--', 0.05: '-.', 0.10: ':', 0.20: (0, (5, 1, 1, 1, 1, 1))}
outdir = 'output/plots_ns1d_sweep9'
os.makedirs(outdir, exist_ok=True)

def fname(q, inj):
    if inj:
        return f"output/ns1d_S1_N2000_Q{q:.2f}_I1_P1.0E+00_A02.00_B01.00_K0.934.dat"
    return f"output/ns1d_S1_N2000_Q{q:.2f}_I0_P0.0E+00_A00.00_B01.00_K0.934.dat"

def curves(inj, title, out):
    fig, ax = plt.subplots(figsize=(8, 6))
    ymin, ymax, n = 0.0, 0.5, 0
    for q in Qs:
        if not os.path.exists(fname(q, inj)):
            continue
        d = np.atleast_2d(np.loadtxt(fname(q, inj)))
        if d.size == 0:
            continue
        n += 1
        y = np.log10(np.maximum(d[:, 1], 1e-30))
        ymin, ymax = min(ymin, y.min() - 0.3), max(ymax, y.max() + 0.3)
        lab = rf'$Q={q}$' + (' (partial)' if d[-1, 0] < 8.99 else '')
        ax.plot(d[:, 0], y, color=colors[q], ls=styles[q], lw=1.0, label=lab)
    if inj:
        ax.axvline(4, color='gray', ls=':', lw=1, label=r'injection stops ($10^4$ yr)')
    ax.set_title(title, fontsize=12)
    ax.set_xlabel(r'$\log_{10}\,(t/\mathrm{yr})$', fontsize=13)
    ax.set_ylabel(r'$\log_{10}\,(B_s/B_0)$', fontsize=13)
    ax.set_xlim(-1, 10)
    ax.set_ylim(max(ymin, -31), ymax)
    ax.minorticks_on()
    ax.grid(alpha=0.25, lw=0.5)
    ax.tick_params(which='both', direction='in', top=True, right=True)
    ax.legend(fontsize=10, loc='best')
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f'{n}/5 curves -> {out}')

curves(True, 'pasta $\\sigma$ reduced $1000\\times$, injection every 1 yr, $\\log g_{max}=2$\n'
             'pre-existing step profile $\\log g=1$, current centred at $x=0.934$',
       f'{outdir}/plot_ns1d_S1_N2000_I1_P1.0E+00_A02.00_B01.00_K0.934.png')
curves(False, 'pasta $\\sigma$ reduced $1000\\times$, no injection\n'
              'pre-existing step profile $\\log g=1$, current centred at $x=0.934$ (cf. Fig 5.6)',
       f'{outdir}/plot_ns1d_S1_N2000_I0_P0.0E+00_A00.00_B01.00_K0.934.png')

b = "output/ns1d_S1_N2000_Q0.10_I1_P1.0E+00_A02.00_B01.00_K0.934_init.dat"
if os.path.exists(b):
    d = np.loadtxt(b)
    x, g = d[:, 0], d[:, 1]
    J = -(np.gradient(np.gradient(g, x), x) - 2 * g / x**2)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.5, 8))
    a1.plot(x, np.log10(np.maximum(g / g.max(), 1e-30)), 'k', lw=1.0)
    a1.set_xlim(1.0, 0.90); a1.set_ylim(-4, 0.2)
    a1.set_ylabel(r'$\log\,g(x)/g_{plateau}$', fontsize=12)
    a1.set_title('Initial g-profile, centre $x=0.934$ (cf. Fig 5.2)', fontsize=11)
    a2.plot(x, J / np.abs(J).max(), 'k', lw=1.0)
    a2.set_xlim(1.0, 0.90)
    a2.set_ylabel(r'$J_\phi(x)/J_{max}$', fontsize=12)
    a2.set_xlabel('x (r/R)', fontsize=12)
    a2.set_title('Corresponding current (cf. Fig 5.3)', fontsize=11)
    for a in (a1, a2):
        a.tick_params(which='both', direction='in', top=True, right=True)
    fig.tight_layout()
    fig.savefig(f'{outdir}/profile_check_K0.934.png', dpi=150)
    print('profile check saved')
plt.show()
