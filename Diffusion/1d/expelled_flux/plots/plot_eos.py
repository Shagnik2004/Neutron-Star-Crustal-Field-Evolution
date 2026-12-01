import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from scipy.integrate import solve_ivp, cumulative_trapezoid

# thesis (PGPLOT-like) style: black, thin, boxed, inward ticks on all sides, italic labels
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans', 'Helvetica', 'Arial'],
    'mathtext.fontset': 'dejavusans', 'mathtext.default': 'it',
    'axes.linewidth': 0.8, 'axes.grid': False,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'xtick.major.size': 6, 'ytick.major.size': 6, 'xtick.minor.size': 3, 'ytick.minor.size': 3,
    'xtick.major.width': 0.8, 'ytick.major.width': 0.8,
})
G, c, Msun = 6.67430e-8, 2.99792458e10, 1.98847e33
path = os.path.expanduser("~/Fortran/TOV_Solver/output/density_profile_1p4Msun.dat")

raw = np.atleast_2d(np.genfromtxt(path, comments='#', invalid_raise=False))
raw = raw[~np.isnan(raw).any(axis=1)]
used = set()
def find(test):
    for j in range(raw.shape[1]):
        if j not in used and test(raw[:, j].min(), raw[:, j].max()):
            used.add(j)
            return j
    return None
j_r = find(lambda lo, hi: abs(hi - 11.3376) < 0.05 or abs(hi - 1.13376e6) < 500)
j_rho = find(lambda lo, hi: 1e14 <= hi <= 1e16 or 14 <= hi <= 16.5)
j_m = find(lambda lo, hi: 1.2 <= hi <= 1.6 or 2.4e33 <= hi <= 3.2e33)
j_p = find(lambda lo, hi: 1e32 <= hi <= 1e37 or 32 <= hi <= 37.5)
print("detected columns -> r:", j_r, " rho:", j_rho, " m:", j_m, " P:", j_p)
if j_r is None or j_rho is None:
    raise SystemExit("could not identify r and rho columns")

r = raw[:, j_r]
r_km = r if r.max() < 1e3 else r / 1e5
rho = raw[:, j_rho]
if rho.max() < 20:
    rho = 10.0 ** rho
keep = [0]
for i in range(1, len(r_km)):
    if r_km[i] > r_km[keep[-1]]:
        keep.append(i)
keep = np.array(keep)
r_km, rho = r_km[keep], rho[keep]
r_cm = r_km * 1e5
R_km = r_km[-1]
x = r_km / R_km

if j_m is not None:
    mcol = raw[keep, j_m]
    m_g = mcol * Msun if mcol.max() < 100 else mcol
else:
    m_g = cumulative_trapezoid(4 * np.pi * r_cm**2 * rho, r_cm, initial=0.0)
if j_p is not None:
    pcol = raw[keep, j_p]
    P = 10.0 ** pcol if pcol.max() < 100 else pcol
else:
    def dPdr(rr, P_):
        rh = np.interp(rr, r_cm, rho)
        mm = np.interp(rr, r_cm, m_g)
        return -G * (rh + P_ / c**2) * (mm + 4 * np.pi * rr**3 * P_ / c**2) / (rr**2 * (1 - 2 * G * mm / (rr * c**2)))
    sol = solve_ivp(dPdr, (r_cm[-1], r_cm[0]), [0.0], t_eval=r_cm[::-1], method='LSODA', rtol=1e-8, atol=1.0)
    P = sol.y[0][::-1]
M, R = m_g[-1], r_cm[-1]
print(f"check: R = {R_km:.4f} km, M = {M/Msun:.4f} Msun, g_s = {G*M/(R**2*np.sqrt(1-2*G*M/(R*c**2))):.4e} cm/s^2")

outdir = "output/plots_eos"
os.makedirs(outdir, exist_ok=True)
def panel(xv, yv, xl, yl, fn, zoom=False):
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    mask = (xv >= 0.88) if zoom else np.ones_like(xv, bool)
    ax.plot(xv[mask], yv[mask], color='k', lw=0.8)
    if zoom:
        for xb in (0.923897, 0.929071):
            ax.axvline(xb, color='k', ls='--', lw=0.6)
        ax.invert_xaxis()                      # surface at left, as in the thesis figures
    ax.set_xlabel(xl, fontsize=12)
    ax.set_ylabel(yl, fontsize=12)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    fig.tight_layout()
    fig.savefig(f"{outdir}/{fn}.png", dpi=150)

msun = m_g / Msun
lrho, lP = np.log10(rho), np.log10(np.maximum(P, 1e-30))
panel(r_km, msun, r'$r\ (km)$', r'$m\ (M_\odot)$', 'm_vs_r')
panel(r_km, lrho, r'$r\ (km)$', r'$log\ \rho\ (g\ cm^{-3})$', 'rho_vs_r')
panel(r_km, lP, r'$r\ (km)$', r'$log\ P\ (dyn\ cm^{-2})$', 'P_vs_r')
panel(x, lrho, r'$x\ (r/R)$', r'$log\ \rho\ (g\ cm^{-3})$', 'rho_vs_x', zoom=True)
panel(x, lP, r'$x\ (r/R)$', r'$log\ P\ (dyn\ cm^{-2})$', 'P_vs_x', zoom=True)
panel(x, msun, r'$x\ (r/R)$', r'$m\ (M_\odot)$', 'm_vs_x', zoom=True)
print("saved 6 plots in", outdir)
plt.show()
