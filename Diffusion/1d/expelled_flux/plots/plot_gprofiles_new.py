import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 11,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
                     "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True})
N = 2000
x = 0.9 + np.arange(N) * 0.1 / (N - 1); dx = x[1] - x[0]
def g_init(xm, logg_inj=1.0, logg_crust=0.0, sig_step=0.006, x_inj=0.926484, sig_bump=0.0025):
    c = np.cumsum(np.exp(-(x - xm)**2 / (2*sig_step**2))) * dx / (sig_step*np.sqrt(2*np.pi))
    c = 10**logg_crust * c / c.max()
    b = 10**logg_inj * np.exp(-(x - x_inj)**2 / (2*sig_bump**2))
    return c + b
for xm in (0.94, 0.96, 0.98):
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.plot(x, g_init(xm), color="k", lw=1.1)
    ax.set(xlim=(0.92, 1.0), ylim=(0, 10.5), xlabel=r"$x\ (r/R)$", ylabel=r"$g$")
    fig.tight_layout()
plt.show()
