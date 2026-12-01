import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import glob
import re
import os

frame_files = sorted(
    glob.glob("output/movie_frames/frame_*.dat"),
    key=lambda f: int(re.search(r'frame_(\d+)\.dat', f).group(1))
)

if not frame_files:
    raise SystemExit("No frame files found in output/movie_frames/ -- run ./diffuse_movie first.")

print(f"Found {len(frame_files)} frames")

# Load all frames into memory up front (keeps the animation loop simple/fast)
frames = []
for fname in frame_files:
    with open(fname) as f:
        header = f.readline()
    t_val = float(header.split('=')[-1])
    data = np.loadtxt(fname, skiprows=1)
    frames.append((t_val, data[:, 0], data[:, 1], data[:, 2]))

# Fixed y-axis: use the peak height at t=0 (the tallest the curve will ever be)
u_max = frames[0][2].max() * 1.1

fig, ax = plt.subplots(figsize=(8, 5.5))
line_num, = ax.plot([], [], color='blue', lw=1.5, label='numeric (Crank-Nicolson)')
line_exact, = ax.plot([], [], color='black', lw=1, ls='--', label='analytic')
time_text = ax.text(0.02, 0.92, '', transform=ax.transAxes, fontsize=11)

ax.set_xlim(-40, 40)
ax.set_ylim(0, u_max)
ax.set_xlabel('x', fontsize=12)
ax.set_ylabel('u(x,t)', fontsize=12)
ax.set_title('1D Diffusion of a Gaussian', fontsize=13)
ax.legend(fontsize=10, loc='upper right')
ax.grid(alpha=0.3)

def init():
    line_num.set_data([], [])
    line_exact.set_data([], [])
    time_text.set_text('')
    return line_num, line_exact, time_text

def update(i):
    t_val, x, u_num, u_exact = frames[i]
    line_num.set_data(x, u_num)
    line_exact.set_data(x, u_exact)
    time_text.set_text(f't = {t_val:.2f}')
    return line_num, line_exact, time_text

anim = animation.FuncAnimation(
    fig, update, frames=len(frames), init_func=init,
    blit=True, interval=50
)

os.makedirs("output", exist_ok=True)

try:
    writer = animation.FFMpegWriter(fps=20, bitrate=1800)
    anim.save("output/diffusion_movie.mp4", writer=writer)
    print("Saved output/diffusion_movie.mp4")
except (FileNotFoundError, RuntimeError) as e:
    print(f"ffmpeg not available ({e}), falling back to GIF...")
    writer = animation.PillowWriter(fps=20)
    anim.save("output/diffusion_movie.gif", writer=writer)
    print("Saved output/diffusion_movie.gif")

plt.show()
