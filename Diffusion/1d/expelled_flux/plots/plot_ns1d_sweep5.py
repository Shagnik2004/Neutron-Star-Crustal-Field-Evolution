import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

Qs = [0.0, 0.01, 0.05, 0.10, 0.20]
periods = [1.0, 10.0, 100.0]
loggs = [1.0, 2.0]
sigmas = [1, 0]
colors = dict(zip(Qs, ['#0b2c5f', '#1f6fb2', '#1596a0', '#2fae7c', '#6aa84f']))
styles = {0.0: '-', 0.01: '--', 0.05: '-.', 0.10: ':', 0.20: (0, (5, 1, 1, 1, 1, 1))}
outdir = 'output/plots_ns1d_sweep5'
os.makedirs(outdir, exist_ok=True)

def data_path(s, q, p, a):
    return f"output/ns1d_S{s}_N2000_Q{q:.2f}_I1_P{p:.1E}_A{a:05.2f}_B01.00_W0.050.dat"

def load(pth):
    if not os.path.exists(pth):
        return None
    try:
        d = np.atleast_2d(np.loadtxt(pth))
    except Exception:
        return None
    return d if d.size and d.shape[1] >= 2 else None

made = 0
for s in sigmas:
    for p in periods:
        for a in loggs:
            fig, ax = plt.subplots(figsize=(8, 6))
            n_curves, ymax, ymin = 0, 0.5, 0.0
            for q in Qs:
                d = load(data_path(s, q, p, a))
                if d is None:
                    continue
                n_curves += 1
                y = np.log10(np.maximum(d[:, 1], 1e-30))
                ymax = max(ymax, y.max() + 0.5)
                ymin = min(ymin, y.min() - 0.5)
                lab = rf'$Q={q}$' + (' (partial)' if d[-1, 0] < 8.99 else '')
                ax.plot(d[:, 0], y, color=colors[q], ls=styles[q], lw=1.0, label=lab)
            if n_curves == 0:
                plt.close(fig)
                continue
            ax.axvline(4, color='gray', ls=':', lw=1, label=r'injection stops ($10^4$ yr)')
            sig = r'pasta $\sigma$ reduced $1000\times$' if s == 1 else r'pasta $\sigma$ not reduced'
            ax.set_title(f'1D, {sig}\n' + rf'injection every {p:g} yr, $\log g_{{max}}={a:.0f}$, pre-existing field $\log g=1$, FWHM 0.05, at $x=0.96$',
                         fontsize=12)
            ax.set_xlabel(r'$\log_{10}\,(t/\mathrm{yr})$', fontsize=13)
            ax.set_ylabel(r'$\log_{10}\,(B_s/B_0)$', fontsize=13)
            ax.set_xlim(-1, 10)
            ax.set_ylim(max(ymin, -31), ymax)
            ax.minorticks_on()
            ax.grid(alpha=0.25, lw=0.5)
            ax.tick_params(which='both', direction='in', top=True, right=True)
            ax.legend(fontsize=10, loc='best')
            fig.tight_layout()
            out = f"{outdir}/plot_ns1d_S{s}_N2000_I1_P{p:.1E}_A{a:05.2f}_B01.00_W0.050.png"
            fig.savefig(out, dpi=150)
            plt.close(fig)
            made += 1
            print(f'{n_curves}/5 curves -> {out}')
print(f'plots written: {made}/12')
