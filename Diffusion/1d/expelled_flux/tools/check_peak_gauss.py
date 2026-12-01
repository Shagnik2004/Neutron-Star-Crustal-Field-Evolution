import re
from io import StringIO
import numpy as np

def load_fixed(path, skiprows):
    with open(path) as fh:
        lines = fh.readlines()[skiprows:]
    fixed_lines = [re.sub(r'(\d)-(\d{2,3})\b', r'\1E-\2', line) for line in lines]
    return np.loadtxt(StringIO(''.join(fixed_lines)))

# Reference conversion: g_max = 1+amplitude corresponds to a reference
# surface field of 1e12 G (standard magnetar-scale convention used
# throughout this project, matching the Hall code's B0_gauss).
amplitude = 9.0
B_reference_gauss = 1.0e12
g_max_reference = 1.0 + amplitude
B0_per_unit_g = B_reference_gauss / g_max_reference   # Gauss per unit g

def g_surface_0(x0, amplitude=9.0, sigma_right=0.006/2.3548, x_c=0.90, x_s=1.0):
    """Compute g(x_s) at t=0 for a given anchor x0, matching the
    Fortran driver's exact bump formula."""
    sigma_left = sigma_right * np.sqrt((1.0+amplitude)/amplitude)
    gx = x_s - x0
    if x_s >= x0:
        bump_s = amplitude*np.exp(-gx*gx/(2.0*sigma_right**2))
    else:
        bump_s = amplitude*np.exp(-gx*gx/(2.0*sigma_left**2))
    return 1.0 + bump_s

Q_values = [0.0, 0.01, 0.02, 0.10]
anchors = {'pasta': 0.926484, 'shallow': 0.96}
anchor_filetag = {'pasta': '0.93', 'shallow': '0.96'}

print(f"{'anchor':<10}{'Q':<8}{'peak ratio':<14}{'g_surface_0':<14}{'peak g':<12}{'peak B (G)':<14}{'peak t (yr)':<14}")
for anchor_name, x0 in anchors.items():
    g0 = g_surface_0(x0)
    for Qval in Q_values:
        fpath = f"output/pasta_1d_par2_Q{Qval:.2f}_x0_{anchor_filetag[anchor_name]}.dat"
        data = load_fixed(fpath, skiprows=2)
        logt, ratio = data[:,0], data[:,1]
        peak_idx = np.argmax(ratio)
        peak_ratio = ratio[peak_idx]
        peak_t_yr = 10.0**logt[peak_idx]
        peak_g = peak_ratio * g0
        peak_B_gauss = peak_g * B0_per_unit_g
        print(f"{anchor_name:<10}{Qval:<8.2f}{peak_ratio:<14.6E}{g0:<14.6f}{peak_g:<12.6E}{peak_B_gauss:<14.6E}{peak_t_yr:<14.6E}")
