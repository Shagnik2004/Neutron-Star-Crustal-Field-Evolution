import numpy as np

B_calib = 1.0e12 / 10.5   # Gauss per unit g, calibrated to A=9.5 -> deep field 1e12 G

n_amp = 8
print(f"{'A':>12} {'deep B_0 (G)':>14} {'peak surf B (G)':>16} {'peak logt':>10}")
for ia in range(1, n_amp+1):
    with open(f"output/bump_arrival_v3_{ia}.dat") as f:
        header = f.readline()
    amp = float(header.split('=')[-1])
    data = np.loadtxt(f"output/bump_arrival_v3_{ia}.dat", skiprows=1)
    logt, g_raw = data[:,0], data[:,1]

    deep_B0 = (1.0 + amp) * B_calib
    idx_peak = np.argmax(g_raw)
    peak_surf_B = g_raw[idx_peak] * B_calib
    peak_logt = logt[idx_peak]

    print(f"{amp:12.3e} {deep_B0:14.3e} {peak_surf_B:16.3e} {peak_logt:10.2f}")
