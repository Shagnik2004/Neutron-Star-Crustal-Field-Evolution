import glob, sys
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
for f in sorted(glob.glob(sys.argv[1].rstrip('/') + "/*.png")):
    fig = plt.figure(figsize=(8, 6))
    plt.imshow(mpimg.imread(f))
    plt.axis('off')
    fig.canvas.manager.set_window_title(f.split('/')[-1])
    plt.tight_layout(pad=0)
plt.show()
