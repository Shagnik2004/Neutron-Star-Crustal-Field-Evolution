import os
src = open("plot_chapter5.py").read().split('if "--validate"')[0]
exec(src)                                   # reuse fn/load/three_panel/periods_Q0/compare_anchors

DEST = os.environ.get("DEST") or os.path.expanduser("~/Downloads/NCRA Project/Plots/New Rep Plots")
os.makedirs(DEST, exist_ok=True)

def save(name):
    fig = plt.gcf()
    path = os.path.join(DEST, name)
    fig.savefig(path, dpi=100)
    plt.close(fig)
    print("saved", path)

# no pre-existing field (Figs 22-24): NoPre_{1000,100,10}x_ContInj.png
for red in (1000, 100, 10):
    three_panel(red, "none", ""); save(f"NoPre_{red}x_ContInj.png")

# pre-existing field at x_m = 0.94 / 0.96 / 0.98 (Figs 30-43)
for X in ("0.94", "0.96", "0.98"):
    tag = "Pre" + X.replace(".", "")                    # Pre094, Pre096, Pre098
    for red in (1000, 100, 10):
        three_panel(red, X, ""); save(f"{tag}_{red}x_ContInj.png")
    periods_Q0(1000, X, "");     save(f"{tag}_1000x_Periods.png")

# anchor comparison (Fig 44)
compare_anchors(1000); save("Anchors_1000x_Periods.png")
