#!/usr/bin/env python3
"""Build the app icon (macapp/scripts/AppIcon.icns) from the repo's peartree_logo.png.

macOS icon grid: 1024 canvas, an 824 x 824 continuous-corner rounded rectangle centred on it
(100 px margin for the system-style drop shadow), artwork inside, no text.
Usage: python3 macapp/scripts/make_icon.py   (needs Pillow + numpy; iconutil from macOS)
"""
import subprocess, sys, tempfile
from pathlib import Path
import numpy as np
from PIL import Image, ImageFilter

HERE = Path(__file__).resolve().parent
LOGO = HERE.parent.parent / "peartree_logo.png"
OUT = HERE / "AppIcon.icns"
S, BODY, SS = 1024, 824, 4          # canvas, body size, supersampling


def squircle_mask(size, n=5.0):
    """Superellipse |x|^n + |y|^n <= 1: the continuous-corner shape of macOS icons."""
    c = (np.arange(size * SS) + 0.5) / (size * SS) * 2 - 1
    x, y = np.meshgrid(c, c)
    m = (np.abs(x) ** n + np.abs(y) ** n <= 1).astype(np.uint8) * 255
    return Image.fromarray(m, "L").resize((size, size), Image.LANCZOS)


def vgrad(size, top, bottom):
    t = np.linspace(0, 1, size)[:, None, None]
    a = np.array(top, float)[None, None, :] * (1 - t) + np.array(bottom, float)[None, None, :] * t
    return Image.fromarray(np.repeat(a, size, axis=1).astype(np.uint8), "RGB")


def main():
    mask = squircle_mask(BODY)
    off = (S - BODY) // 2
    icon = Image.new("RGBA", (S, S), (0, 0, 0, 0))

    # system-style drop shadow under the body
    sh = Image.new("L", (S, S), 0)
    sh.paste(mask.point(lambda v: int(v * 0.30)), (off, off + 12))
    sh = sh.filter(ImageFilter.GaussianBlur(14))
    icon.paste(Image.new("RGBA", (S, S), (0, 0, 0, 255)), (0, 0), sh)

    # body: soft cream -> spring-green gradient, a faint light bloom behind the canopy
    body = vgrad(BODY, (254, 254, 246), (208, 232, 178)).convert("RGBA")
    yy, xx = np.mgrid[0:BODY, 0:BODY]
    d = np.hypot((xx - BODY / 2) / (BODY * 0.55), (yy - BODY * 0.40) / (BODY * 0.50))
    bloom = Image.fromarray((np.clip(1 - d, 0, 1) ** 1.5 * 150).astype(np.uint8), "L")
    body.paste(Image.new("RGBA", (BODY, BODY), (255, 255, 255, 255)), (0, 0), bloom)
    # thin inner highlight at the top edge, darker rim at the bottom (subtle depth)
    edge = Image.new("L", (BODY, BODY), 0)
    inner = squircle_mask(BODY - 8)
    edge.paste(inner, (4, 4))
    rim = Image.fromarray(np.clip(np.array(mask, int) - np.array(edge, int), 0, 255).astype(np.uint8), "L")
    rim_col = vgrad(BODY, (255, 255, 255), (150, 185, 120)).convert("RGBA")
    body.paste(rim_col, (0, 0), rim.point(lambda v: int(v * 0.8)))
    icon.paste(body, (off, off), mask)

    # the tree: the logo without its wordmark, trimmed to its ink
    logo = Image.open(LOGO).convert("RGBA")
    logo = logo.crop((0, 0, logo.width, 768))                 # wordmark starts below the ground line
    logo = logo.crop(logo.getchannel("A").point(lambda v: 255 if v > 16 else 0).getbbox())
    h = int(BODY * 0.80)
    w = round(logo.width * h / logo.height)
    if w > BODY * 0.84:
        w = int(BODY * 0.84); h = round(logo.height * w / logo.width)
    tree = logo.resize((w, h), Image.LANCZOS)
    tx, ty = (S - w) // 2, off + (BODY - h) // 2 + 6
    # soft contact shadow so the tree sits on the tile
    ts = Image.new("L", (S, S), 0)
    ts.paste(tree.getchannel("A").point(lambda v: int(v * 0.28)), (tx, ty + 8))
    ts = ts.filter(ImageFilter.GaussianBlur(9))
    clip = Image.new("L", (S, S), 0); clip.paste(mask, (off, off))
    ts = Image.fromarray((np.array(ts, int) * np.array(clip, int) // 255).astype(np.uint8), "L")
    icon.paste(Image.new("RGBA", (S, S), (20, 60, 20, 255)), (0, 0), ts)
    icon.alpha_composite(tree, (tx, ty))

    with tempfile.TemporaryDirectory() as td:
        iset = Path(td) / "AppIcon.iconset"; iset.mkdir()
        for pt in (16, 32, 128, 256, 512):
            for sc in (1, 2):
                px = pt * sc
                icon.resize((px, px), Image.LANCZOS).save(iset / f"icon_{pt}x{pt}{'@2x' if sc == 2 else ''}.png")
        subprocess.run(["iconutil", "-c", "icns", str(iset), "-o", str(OUT)], check=True)
    if len(sys.argv) > 1:
        icon.save(sys.argv[1])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
