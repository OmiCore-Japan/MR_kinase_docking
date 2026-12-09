#!/usr/bin/env python3
"""Screen-resolution copies of every figure, for embedding in the review PDF.

The figure files supplied to the journal are 600 dpi, which is what the printed
page needs. Embedding those same rasters in the manuscript PDF pushed it past
17 MB, over the usual 10 MB upload limit, with no benefit: nobody reads the
review copy at 600 dpi. These copies are capped at 1800 px on the long edge,
about 245 dpi across a 7.4 in page, and are used only by the composed
manuscript. The separate figure files are untouched.
"""
import os, glob
from PIL import Image

os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/..")
MAX = 1800
for src in sorted(glob.glob("figures/*.png") + glob.glob("figures/supplementary/*.png")):
    rel = os.path.relpath(src, "figures")
    dst = os.path.join("figures/embed", rel)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    im = Image.open(src).convert("RGB")
    if max(im.size) > MAX:
        sc = MAX / max(im.size)
        im = im.resize((round(im.width*sc), round(im.height*sc)), Image.LANCZOS)
    im.save(dst, dpi=(245, 245), optimize=True)
    print(f"  {rel:48s} {os.path.getsize(src)/1e6:5.2f} -> {os.path.getsize(dst)/1e6:5.2f} MB")
