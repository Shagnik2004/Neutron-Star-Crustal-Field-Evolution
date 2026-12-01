import numpy as np

print(f"{'curve':>6} {'N=500 final':>14} {'N=2000 final':>14} {'rel diff (%)':>14}")
for i in range(1, 6):
    d500 = np.loadtxt(f"output/g_curve_{i}.dat", skiprows=1)
    d2000 = np.loadtxt(f"output/g_curve_hires_{i}.dat", skiprows=1)
    B500 = d500[-1, 1]
    B2000 = d2000[-1, 1]
    reldiff = 100*abs(B2000-B500)/B500
    print(f"{i:6d} {B500:14.6f} {B2000:14.6f} {reldiff:14.4f}")
