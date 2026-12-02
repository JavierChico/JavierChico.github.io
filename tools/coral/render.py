"""Render a raw float32 Gray-Scott V field with the site's pink palette."""
import sys
from pathlib import Path
import numpy as np
from PIL import Image
n = int(sys.argv[2])
v = np.fromfile(sys.argv[1], dtype=np.float32).reshape(n, n)
if not np.isfinite(v).all():
    raise ValueError('Non-finite concentrations')
k = np.clip(v / .6, 0, 1) ** .7
rgb = np.stack((255*k, 80*k*k, 155*k), axis=-1).round().astype(np.uint8)
Image.fromarray(rgb).save(sys.argv[3], optimize=True)
print('v range:', float(v.min()), float(v.max()), 'nonzero pixels:', int((v > .001).sum()))
