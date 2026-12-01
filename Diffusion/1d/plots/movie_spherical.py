import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import glob
import re
import os

frame_files = sorted(
    glob.glob("output/movie_frames_sph/frame_*.dat"),
    key=lambda f: int(re.search(r'frame_(\d+)\.dat', f).group(1))
)

if not frame_files:
    raise SystemExit("No frames found -- run ./diffuse_movie_spherical first.")

print(f"Found {len(frame_files)} frames")

frames = []
for fname in frame_files:
    with open(fname) as f:
        header = f.readline()
    t_val = float(header.split('=')[-1])
    data = np.loadtxt(fname, skiprows=1)
    frames.append((t_val, data[:, 0], data[:, 1], data[:, 2]))

u_max = frames[0][2].max() * 1.1

fig, ax = plt.subplots(figsize=(8, 5.5))
line_num, = ax.plot([], [], color='blue', lw=1.5, label='numeric (Crank-Nicolson, spherical)')
line_exact, = ax.plot([], [], color='black', lw=1, ls='--', label='analytic')
time_text = ax.text(0.02, 0.92, '', transform=ax.transAxes, fontsize=11)

ax.set_xlim(9.0, 10.0)
ax.set_ylim(0, u_max)
ax.set_xlabel('r [km]', fontsize=12)
ax.set_ylabel('u(r,t)', fontsize=12)
ax.set_title('Diffusion in a Spherical Shell (crust geometry)\nD=0.1 (placeholder, real physics TBD)', fontsize=12)
ax.legend(fontsize=9, loc='upper right')
ax.grid(alpha=0.3)

def init():
    line_num.set_data([], [])
    line_exact.set_data([], [])
    time_text.set_text('')
    return line_num, line_exact, time_text

def update(i):
    t_val, r, u_num, u_exact = frames[i]
    line_num.set_data(r, u_num)
    line_exact.set_data(r, u_exact)
    time_text.set_text(f't = {t_val:.5f}')
    return line_num, line_exact, time_text

anim = animation.FuncAnimation(
    fig, update, frames=len(frames), init_func=init,
    blit=True, interval=50
)

os.makedirs("output", exist_ok=True)

try:
    writer = animation.FFMpegWriter(fps=20, bitrate=1800)
    anim.save("output/diffusion_movie_spherical.mp4", writer=writer)
    print("Saved output/diffusion_movie_spherical.mp4")
except (FileNotFoundError, RuntimeError) as e:
    print(f"ffmpeg not available ({e}), falling back to GIF...")
    writer = animation.PillowWriter(fps=20)
    anim.save("output/diffusion_movie_spherical.gif", writer=writer)
    print("Saved output/diffusion_movie_spherical.gif")

plt.show()
