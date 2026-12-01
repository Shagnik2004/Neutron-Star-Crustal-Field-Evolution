import os
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'
Qs = [0.0, 0.01, 0.05, 0.10, 0.20]
colors = dict(zip(Qs, ['#0b2c5f', '#1f6fb2', '#1596a0', '#2fae7c', '#6aa84f']))
styles = {0.0: '-', 0.01: '--', 0.05: '-.', 0.10: ':', 0.20: (0, (5, 1, 1, 1, 1, 1))}
outdir = 'output/plots_ns1d_sweep11'
os.makedirs(outdir, exist_ok=True)
made = 0
for p in [1.0, 10.0, 100.0]:
    fig, ax = plt.subplots(figsize=(8, 6))
    ymin, ymax, n = 0.0, 0.5, 0
    for q in Qs:
        f = f"output/ns1d_S1_N2000_Q{q:.2f}_I1_P{p:.1E}_A04.00_B03.00_K0.934.dat"
        if not os.path.exists(f):
            continue
        d = np.atleast_2d(np.loadtxt(f))
        if d.size == 0:
            continue
        n += 1
        y = np.log10(np.maximum(d[:, 1], 1e-30))
        ymin, ymax = min(ymin, y.min() - 0.3), max(ymax, y.max() + 0.3)
        lab = rf'$Q={q}$' + (' (partial)' if d[-1, 0] < 8.99 else '')
        ax.plot(d[:, 0], y, color=colors[q], ls=styles[q], lw=1.0, label=lab)
    if n == 0:
        plt.close(fig)
        continue
    ax.axvline(4, color='gray', ls=':', lw=1, label=r'injection stops ($10^4$ yr)')
    ax.set_title('1D, pasta $\\sigma$ reduced $1000\\times$\n'
                 rf'injection every {p:g} yr, $\log g_{{max}}=4$, pre-existing step profile $\log g=3$, centre $x=0.934$',
                 fontsize=11)
    ax.set_xlabel(r'$\log_{10}\,(t/\mathrm{yr})$', fontsize=13)
    ax.set_ylabel(r'$\log_{10}\,(B_s/B_0)$', fontsize=13)
    ax.set_xlim(-1, 10)
    ax.set_ylim(max(ymin, -31), ymax)
    ax.minorticks_on()
    ax.grid(alpha=0.25, lw=0.5)
    ax.tick_params(which='both', direction='in', top=True, right=True)
    ax.legend(fontsize=10, loc='best')
    fig.tight_layout()
    out = f"{outdir}/plot_ns1d_S1_N2000_I1_P{p:.1E}_A04.00_B03.00_K0.934.png"
    fig.savefig(out, dpi=150)
    made += 1
    print(f'{n}/5 curves -> {out}')
print(f'plots written: {made}/3')
plt.show()
