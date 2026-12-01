#!/usr/bin/env python3
# log(Bs/B0) vs log(t/yr), one figure per case (no field / crustal field).
# usage: python3 plot_v2.py <dir_with_dat_files> [tag]
import sys, re, glob, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

src = sys.argv[1]
tag = sys.argv[2] if len(sys.argv) > 2 else os.path.basename(os.path.normpath(src))
outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Plots")
os.makedirs(outdir, exist_ok=True)

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "dejavuserif", "font.size": 13,
                     "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True})
ls = {0.0: "-", 0.1: "--", 0.2: "-.", 0.3: ":", 0.4: (0, (3, 1, 1, 1, 1, 1))}
ylim = {0: (-6, 4.5), 1: (-0.6, 4.5)}          # (no field, crustal field); edit if you like
name = {0: "no pre-existing field", 1: "with pre-existing crustal field"}

runs = {}
meta = {}
def read_meta(f):
    m = {"period": None, "logg": 0.8, "pr": 1000.0, "eps": 0.0, "cn": 0, "dts": None}
    for l in open(f):
        if not l.startswith("#"): break
        mm = re.search(r"period_yr=\s*([0-9.eE+-]+)", l)
        if mm: m["period"] = float(mm.group(1))
        mm = re.search(r"logg=\s*([0-9.eE+-]+)", l)
        if mm: m["logg"] = float(mm.group(1))
        mm = re.search(r"pasta sigma reduction factor.*=\s*([0-9.eE+-]+)", l)
        if mm: m["pr"] = float(mm.group(1))
        mm = re.search(r"FILTER_EPS.*=\s*([0-9.eE+-]+)", l)
        if mm: m["eps"] = float(mm.group(1))
        mm = re.search(r"COARSE_N.*=\s*(\d+)", l)
        if mm: m["cn"] = int(mm.group(1))
        mm = re.search(r"DT_SAFETY=\s*([0-9.]+)", l)
        if mm: m["dts"] = float(mm.group(1))
    return m
for f in sorted(glob.glob(os.path.join(src, "**", "*_V2.dat"), recursive=True)):
    b = os.path.basename(f)
    mq = re.search(r"_Q(\d+\.\d+)_", b)
    if not mq: continue
    init = 0 if "_B_none" in b else 1 if "_Kc" in b else None   # NB: every file name contains "_I1_", so use B_none / Kc
    if init is None: continue
    rows = []
    for l in open(f):
        if l.startswith("#") or not l.strip(): continue
        try: rows.append([float(v) for v in l.split()])
        except ValueError: pass
    if rows:
        meta = read_meta(f)
        n = min(len(r) for r in rows)
        runs[(float(mq.group(1)), init)] = np.array([r[:n] for r in rows])
        print(f"{b}: {len(rows)} rows, log t {rows[0][0]:.2f} .. {rows[-1][0]:.2f}, g_surf first {rows[0][1]:.3g} last {rows[-1][1]:.3g}")

for init in (0, 1):
    sel = [(Q, d) for (Q, I), d in sorted(runs.items()) if I == init]
    if not sel: print("no runs for", name[init]); continue
    fig, ax = plt.subplots(figsize=(8.5, 6.4))
    for Q, d in sel:
        g = np.clip(np.abs(d[:, 1]), 1e-300, None)       # column 2 = surface g = Bs/B0
        ax.plot(d[:, 0], np.log10(g), color="k", lw=1.2, ls=ls.get(Q, "-"), label=rf"$Q={Q:.1f}$")
    ax.set_ylim(*ylim[init])
    ax.set_xlabel(r"$\log\ (t/\mathrm{yr})$"); ax.set_ylabel(r"$\log\ (B_s/B_0)$")
    pas = r"pasta $\sigma$ not reduced" if meta["pr"] == 1 else rf"pasta-only $\sigma$ reduced ${meta['pr']:g}\times$"
    per = f"{meta['period']:g}" if meta["period"] else "?"
    l1 = rf"2D, Hall on, $100\times100$: {pas}, injection every {per} yr, $\log g_{{max}}={meta['logg']:g}$, {name[init]}"
    l2 = rf"DT_SAFETY={meta['dts'] if meta['dts'] else '?'}, state filter $\epsilon$={meta['eps']:g}, Hall-tendency smoothing passes={meta['cn']}"
    ax.set_title(l1 + "\n" + l2, fontsize=9)
    ax.legend(loc="upper left", frameon=True, fancybox=False, edgecolor="0.7", fontsize=11)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        p = os.path.join(outdir, f"logBs_B0_{tag}_{'crustal' if init else 'nofield'}.{ext}")
        fig.savefig(p, dpi=250); print("saved", p)
