s = open("plot_chapter5.py").read()
def rep(a, b):
    global s
    assert s.count(a) == 1, a
    s = s.replace(a, b)
# three-panel figures: bigger legend + anchor label top-left
rep('ax.legend(loc="lower left", fontsize=8, frameon=True, edgecolor="k", fancybox=False)',
    'ax.legend(loc="lower left", fontsize=10, frameon=True, edgecolor="k", fancybox=False)\n'
    '        if X != "none": ax.text(0.03, 0.96, rf"$x_0={X}$", transform=ax.transAxes, ha="left", va="top", fontsize=14)')
# single-panel period figures: legend moved to lower left, bigger, anchor label top-left
rep('ax.legend(loc="upper left", fontsize=9, frameon=True, edgecolor="k", fancybox=False)',
    'ax.legend(loc="lower left", fontsize=11, frameon=True, edgecolor="k", fancybox=False)\n'
    '    ax.text(0.03, 0.96, rf"$x_0={X}$", transform=ax.transAxes, ha="left", va="top", fontsize=14)')
# anchor-comparison figure: bigger legend
rep('ax.legend(loc="upper left", fontsize=8, frameon=True, edgecolor="k", fancybox=False)',
    'ax.legend(loc="upper left", fontsize=10, frameon=True, edgecolor="k", fancybox=False)')
open("plot_chapter5.py", "w").write(s)
print("patched")
