#!/usr/bin/env python
"""snapgrid.py - grid and average utilities for MD snapshot renders.

Two modes, both taking any number of images:

  grid     combine images into an N x K contact sheet, aspect preserved
  average  pixel-wise mean of registered snapshots (+ optional fluctuation map)

Scientific caveat on `average`
------------------------------
A pixel-wise mean of snapshot IMAGES is not a structural average and not an
ensemble mean structure. It is only meaningful when every frame was rendered
from the same camera orientation and the same atom colouring, and it blurs any
region that moves: a flexible loop stays sharp only if it never moves, and any
moving atom smears into its mean position. Report it as an illustrative overlay,
never as a refined model or as evidence of convergence.

The per-pixel standard deviation (std_map) is the useful companion output: it is
a crude flexibility map - bright regions are mobile. It is not a substitute for
per-residue RMSF, which is computed from coordinates rather than pixels.

Fixes applied relative to the pasted snippets:
  * img3 was reassigned three times, so 'four.png' and 'five.png' were silently
    dropped and the divisor stayed 3 regardless of how many files were read.
  * .resize(new_size) was called twice on the same image.
  * averaging RGBA directly mixes colour with alpha, so transparent pixels
    contribute (0,0,0) and produce dark fringes. Images are composited onto a
    solid background first.
  * grid resize ignored aspect ratio, distorting every image.
  * grid background was hard-coded white.
  * os.listdir order is arbitrary; files are now sorted.
"""
from __future__ import annotations

import argparse
import os
import sys

try:
    from PIL import Image, ImageDraw, ImageFont, ImageOps
    import numpy as np
except ImportError as e:
    print(f"Missing dependency: {e}\n  pip install pillow numpy")
    sys.exit(1)

IMG_EXT = ('.png', '.jpg', '.jpeg', '.bmp', '.webp', '.tiff', '.tif')


# ---------------------------------------------------------------- helpers
def list_images(folder, ext=IMG_EXT):
    files = sorted(f for f in os.listdir(folder) if f.lower().endswith(ext))
    if not files:
        raise ValueError(f"No images found in {folder}")
    return files


def load_font(size=14):
    for path in ('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',
                 '/usr/share/fonts/truetype/lato/Lato-Regular.ttf'):
        if os.path.exists(path):
            try:
                return ImageFont.truetype(path, size)
            except Exception:
                pass
    return ImageFont.load_default()


def composite(img, bg):
    """Flatten RGBA onto a solid background so averaging cannot pick up alpha."""
    if img.mode in ('RGBA', 'LA') or (img.mode == 'P' and 'transparency' in img.info):
        img = img.convert('RGBA')
        base = Image.new('RGB', img.size, bg)
        base.paste(img, mask=img.split()[-1])
        return base
    return img.convert('RGB')


def check_uniform(shapes, names):
    """Warn loudly if sizes differ: averaging across sizes is meaningless."""
    if len(set(shapes)) > 1:
        raise ValueError(
            "Images have different sizes and cannot be averaged:\n  " +
            "\n  ".join(f"{n}: {s}" for s, n in list(shapes)[:8]) +
            "\nRe-render all frames with identical dimensions.")
    return shapes[0]


# ------------------------------------------------------------------ grid
def create_super_grid(input_folder, output_path, N, K,
                      resize=True, thumb_size=(500, 500),
                      border_size=5, border_color='goldenrod',
                      bg='white', pad=8, label=False, font_size=14,
                      max_images=None):
    """Combine images into an N-row x K-column grid, aspect ratio preserved."""
    files = list_images(input_folder)
    if max_images:
        files = files[:max_images]
    capacity = N * K
    if len(files) > capacity:
        print(f"  ! {len(files)} images found, grid holds {capacity}; "
              f"using the first {capacity}")
        files = files[:capacity]
    if len(files) < capacity:
        print(f"  ! only {len(files)} images for {N}x{K}={capacity} cells; "
              f"remaining cells stay empty")

    cells = []
    for f in files:
        img = Image.open(os.path.join(input_folder, f))
        img = composite(img, bg)
        if resize:
            # fit inside the box without distorting the aspect ratio
            img.thumbnail(thumb_size, Image.LANCZOS)
            canvas = Image.new('RGB', thumb_size, bg)
            canvas.paste(img, ((thumb_size[0] - img.width) // 2,
                               (thumb_size[1] - img.height) // 2))
            img = canvas
        else:
            img = img.copy()
        if border_size > 0:
            img = ImageOps.expand(img, border=border_size, fill=border_color)
        if label:
            d = ImageDraw.Draw(img)
            d.text((4, 4), f, fill='white', font=load_font(font_size))
        cells.append(img)

    cell_w = max(c.width for c in cells)
    cell_h = max(c.height for c in cells)
    grid = Image.new('RGB', (K * cell_w + (K - 1) * pad,
                             N * cell_h + (N - 1) * pad), bg)
    for i, img in enumerate(cells):
        r, c = divmod(i, K)
        grid.paste(img, (c * (cell_w + pad), r * (cell_h + pad)))
    grid.save(output_path)
    print(f"  grid   : {output_path}  ({grid.width}x{grid.height}, "
          f"{len(cells)} cells, {N}x{K})")
    return output_path


# --------------------------------------------------------------- average
def average_snapshots(input_folder, output_path, std_path=None, scale=3,
                      bg='#0d0221', ext=IMG_EXT, max_images=None,
                      upscale=True):
    """Pixel-wise mean of registered snapshots, plus optional std map.

    scale>1 enlarges the saved file with LANCZOS for viewing. This does not add
    information - prefer saving at native resolution and letting the viewer zoom.
    """
    files = list_images(input_folder, ext)
    if max_images:
        files = files[:max_images]
    print(f"  averaging {len(files)} images from {input_folder}")

    acc = None
    acc2 = None
    n = 0
    size = None
    for f in files:
        img = Image.open(os.path.join(input_folder, f))
        img = composite(img, bg)
        if size is None:
            size = img.size
        elif img.size != size:
            raise ValueError(
                f"size mismatch: {f} is {img.size}, expected {size}. "
                "Averaging needs identical dimensions.")
        a = np.asarray(img, dtype=np.float64)
        acc = a if acc is None else acc + a
        acc2 = a * a if acc2 is None else acc2 + a * a
        n += 1

    mean = acc / n
    var = np.maximum(acc2 / n - mean ** 2, 0.0)
    std = np.sqrt(var)

    def save(arr, path):
        im = Image.fromarray(np.clip(arr, 0, 255).astype(np.uint8))
        if upscale and scale > 1:
            im = im.resize((im.width * scale, im.height * scale), Image.LANCZOS)
        im.save(path)
        return im

    save(mean, output_path)
    print(f"  average: {output_path}  ({size[0]}x{size[1]}, n={n})")

    if std_path:
        # scale std dev to full range so weak motion is still visible
        s = std / (std.max() or 1.0)
        save(s * 255, std_path)
        print(f"  std map: {std_path}  (bright = mobile; illustrative, not RMSF)")

    print(f"  NOTE: a pixel mean is an illustration of where atoms sit on average, "
          f"not a refined structure. Sharp regions are immobile; smeared regions "
          f"are mobile. Do not present it as a converged model.")
    return output_path


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(
        description="Grid / average MD snapshot renders.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mode', choices=['grid', 'average'])
    ap.add_argument('folder')
    ap.add_argument('-o', '--out', default=None)
    ap.add_argument('-N', '--rows', type=int, default=3)
    ap.add_argument('-K', '--cols', type=int, default=4)
    ap.add_argument('--thumb', type=int, default=500)
    ap.add_argument('--no-resize', action='store_true')
    ap.add_argument('--border', type=int, default=5)
    ap.add_argument('--border-color', default='goldenrod')
    ap.add_argument('--bg', default=None,
                   help='page/background colour; default white for grid, '
                        '#0d0221 (render navy) for average')
    ap.add_argument('--pad', type=int, default=8)
    ap.add_argument('--label', action='store_true')
    ap.add_argument('--max', type=int, default=None, help='use only the first N images')
    ap.add_argument('--scale', type=int, default=3,
                   help='upscale factor for average output (1 = native size)')
    ap.add_argument('--std', default=None, help='also write a fluctuation map here')
    a = ap.parse_args()

    if a.mode == 'grid':
        bg = a.bg or 'white'
        out = a.out or os.path.join(a.folder, 'output_grid.png')
        return create_super_grid(a.folder, out, a.rows, a.cols,
                                 resize=not a.no_resize,
                                 thumb_size=(a.thumb, a.thumb),
                                 border_size=a.border,
                                 border_color=a.border_color,
                                 bg=bg, pad=a.pad, label=a.label,
                                 max_images=a.max)
    bg = a.bg or '#0d0221'
    out = a.out or os.path.join(a.folder, 'average_structure.png')
    return average_snapshots(a.folder, out, std_path=a.std, scale=a.scale,
                             bg=bg, max_images=a.max)


if __name__ == '__main__':
    main()
