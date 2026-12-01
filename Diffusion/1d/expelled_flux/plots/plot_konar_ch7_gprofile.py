import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

plt.rcParams['font.family'] = 'serif'
plt.rcParams['mathtext.fontset'] = 'cm'

data = np.loadtxt("output/konar_ch7_gprofile.dat", skiprows=1)
x = data[:, 0]
logg = data[:, 2]

fig, ax = plt.subplots(figsize=(7, 5.5))
ax.plot(x, logg, color='black', lw=0.8)

ax.set_xlabel(r'$x\ (r/R)$', fontsize=15)
ax.set_ylabel(r'$\log\,g(x)$', fontsize=15)

ax.set_xlim(1.0, 0.90)
ax.set_ylim(0, 1.2)   # matches Fig 7.1's own y-range -- everything far
                          # from the peak simply runs off the bottom of
                          # this window, not literally "zero"

ax.xaxis.set_major_locator(ticker.MultipleLocator(0.02))
ax.yaxis.set_major_locator(ticker.MultipleLocator(0.5))

ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, labelsize=12)
for spine in ax.spines.values():
    spine.set_linewidth(0.8)

ax.set_title(r'Ch.7 $g$-profile (direct Gaussian, $x_0=0.925$, $\delta x=0.006$)', fontsize=12)
plt.tight_layout()
plt.savefig("output/konar_ch7_gprofile.png", dpi=150)
print("Saved output/konar_ch7_gprofile.png")
plt.show()
