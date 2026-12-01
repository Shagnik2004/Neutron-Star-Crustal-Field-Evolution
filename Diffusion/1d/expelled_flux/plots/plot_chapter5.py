import os, sys
import numpy as np
import matplotlib.pyplot as plt

OUT = os.environ.get("OUT", "output")
plt.Figure.suptitle = lambda *a, **k: None   # no captions
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 11,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
                     "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True})
LS = ["-", "--", "-.", ":", (0, (3, 1, 1, 1, 1, 1))]
QS = (0.0, 0.01, 0.05, 0.1, 0.2)
PS = (1, 10, 100)
XL = r"$\log_{10}\,(t/\mathrm{yr})$"; YL = r"$\log_{10}\,(B_s/B_0)$"
PAS = {1000: r"$\sigma_{\rm pasta}\times10^{-3}$", 100: r"$\sigma_{\rm pasta}\times10^{-2}$",
       10: r"$\sigma_{\rm pasta}\times10^{-1}$"}

def fn(red, P, X, Q): return f"{OUT}/chap5_S{red}_P{P}_X{X}_Q{Q:.2f}.dat"

def load(f):
    d = np.loadtxt(f, comments="#")
    return d[:, 0], np.log10(np.clip(np.abs(d[:, 1]), 1e-300, None))

def three_panel(red, X, title):
    fig, axs = plt.subplots(1, 3, figsize=(16, 5), sharey=True)
    for ax, P in zip(axs, PS):
        for q, ls in zip(QS, LS):
            f = fn(red, P, X, q)
            if os.path.exists(f):
                t, y = load(f); ax.plot(t, y, color="k", lw=1.1, ls=ls, label=rf"$Q={q:g}$")
        ax.set(xlim=(0, 10), ylim=(-3, 4), xlabel=XL)
        ax.set_title(f"{PAS[red]}, injection every {P} yr", fontsize=10)
        ax.legend(loc="lower left", fontsize=10, frameon=True, edgecolor="k", fancybox=False)
        if X != "none": ax.text(0.03, 0.96, rf"$x_0={X}$", transform=ax.transAxes, ha="left", va="top", fontsize=14)
    axs[0].set_ylabel(YL); fig.suptitle(title, y=0.02, va="bottom", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 1))

def periods_Q0(red, X, title):
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for P, ls in zip(PS, LS):
        f = fn(red, P, X, 0.0)
        if os.path.exists(f):
            t, y = load(f); ax.plot(t, y, color="k", lw=1.1, ls=ls, label=f"every {P} yr")
    ax.set(xlim=(3, 7), ylim=(-3, 4), xlabel=XL, ylabel=YL)
    ax.legend(loc="lower left", fontsize=11, frameon=True, edgecolor="k", fancybox=False)
    ax.text(0.03, 0.96, rf"$x_0={X}$", transform=ax.transAxes, ha="left", va="top", fontsize=14)
    fig.suptitle(title, y=0.02, va="bottom", fontsize=11); fig.tight_layout(rect=(0, 0, 1, 1))

def compare_anchors(red):
    fig, axs = plt.subplots(1, 3, figsize=(16, 5), sharey=True)
    for ax, P in zip(axs, PS):
        for X, ls in zip(("0.94", "0.96", "0.98"), LS):
            f = fn(red, P, X, 0.0)
            if os.path.exists(f):
                t, y = load(f); ax.plot(t, y, color="k", lw=1.1, ls=ls, label=rf"$x_m={X}$")
        ax.set(xlim=(3, 7), ylim=(-3, 4), xlabel=XL); ax.set_title(f"injection every {P} yr", fontsize=10)
        ax.legend(loc="upper left", fontsize=10, frameon=True, edgecolor="k", fancybox=False)
    axs[0].set_ylabel(YL)
    fig.suptitle(r"Fig. 44: $Q=0$, " + PAS[red], y=0.02, va="bottom", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 1))

def validate():
    exp = {("0.94", 1): 1.6517, ("0.94", 10): 0.7174, ("0.94", 100): 0.0984,
           ("0.96", 1): 1.6460, ("0.96", 10): 0.6651, ("0.96", 100): -0.1795,
           ("0.98", 1): 1.6440, ("0.98", 10): 0.6463, ("0.98", 100): -0.3316}
    print("ICTS Kc files (sigma/1000, Q=0) vs new driver, log10(Bs/B0) at log t = 7")
    for (X, P), e in exp.items():
        f = fn(1000, P, X, 0.0)
        if not os.path.exists(f): print(f"  x_m={X} P={P:>3}: missing {f}"); continue
        t, y = load(f); v = np.interp(7.0, t, y)
        print(f"  x_m={X} P={P:>3}: ICTS {e:+.4f}  new {v:+.4f}  diff {v-e:+.4f}  {'OK' if abs(v-e)<0.01 else 'MISMATCH'}")

if "--validate" in sys.argv:
    validate(); sys.exit()
only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
want = lambda k: only is None or only == k

if want("nofield"):
    for red, n in ((1000, 22), (100, 23), (10, 24)):
        three_panel(red, "none", f"Fig. {n}: no pre-existing field")
for X, figs in (("0.94", (30, 31, 32, 33)), ("0.96", (35, 36, 37, 38)), ("0.98", (40, 41, 42, 43))):
    if want(X):
        for red, n in zip((1000, 100, 10), figs[:3]):
            three_panel(red, X, rf"Fig. {n}: $x_m={X}$")
        periods_Q0(1000, X, rf"Fig. {figs[3]}: $x_m={X}$, $Q=0$, " + PAS[1000])
if want("cmp"):
    compare_anchors(1000)
plt.show()
