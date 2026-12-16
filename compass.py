import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

# Reproducible random texture
np.random.seed(42)

# Texture resolution
N = 1000
x = np.linspace(-1, 1, N)
y = np.linspace(-1, 1, N)
X, Y = np.meshgrid(x, y)

# Create warped wood grain
warp = (
    0.050 * np.sin(Y * 12)
    + 0.040 * np.sin(Y * 35)
    + 0.01 * np.random.randn(N, N)
)

grain = (
    np.sin((X + warp) * 80)
    + 0.80 * np.sin((X + warp) * 140)
    + 0.75 * np.sin((X + warp) * 280)
)

# Add subtle natural variation
noise = np.random.randn(N, N) * 0.12
variation = np.sin(X * 5 + Y * 3) * 0.20

texture = grain + noise + variation

# Normalise texture
texture = (texture - texture.min()) / (
    texture.max() - texture.min()
)

# Rustic wood colour palette
from matplotlib.colors import LinearSegmentedColormap

wood_colours = [
    # "#30180e",  # Dark walnut
    # "#60351e",  # Dark brown
    # "#92552f",  # Rustic brown
    # "#bd8150",  # Warm oak
    # "#d6a46d",  # Light wood
    # "#754126",  # Dark grain

    # darker wood
    # "#b46a6a",
    # "#633b3b",
    "#4d3737",
    "#3e3131",
    "#1a1818",
    "#d6a46d"  # Light wood
]

wood_cmap = LinearSegmentedColormap.from_list(
    "rustic_wood", wood_colours
)

