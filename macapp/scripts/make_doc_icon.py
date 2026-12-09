#!/usr/bin/env python3
"""Build the document icon for .peartree files (macapp/scripts/DocIcon.icns).

macOS document shape: a portrait page with a folded top-right corner on a transparent 1024 grid,
soft drop shadow, the app icon's pear tree (same logo, same palette, see make_icon.py) centred on
the page. No app tile behind it. Each size is drawn on its own pixel grid: >= 256 px carries the
full tree plus a "PEARTREE" label, 64-128 px the full tree alone, 16/32 px a simplified tree
(canopy, trunk, pears) with the page edges snapped to whole pixels.
Usage: python3 macapp/scripts/make_doc_icon.py [preview_dir]   (needs Pillow + numpy; iconutil)
"""
import subprocess, sys, tempfile
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

from make_icon import LOGO, vgrad

HERE = Path(__file__).resolve().parent
OUT = HERE / "DocIcon.icns"
W = 2048                                   # working canvas: the 1024 grid, 2x supersampled
U = W / 1024                               # one grid unit in working pixels
PAGE = (180, 76, 844, 924)                 # left, top, right, bottom on the 1024 grid
FOLD, RADIUS = 196, 44
LEAF, TRUNK, PEAR, PEAR_HI = (62, 132, 52), (38, 92, 40), (250, 190, 32), (255, 222, 96)
FONT = "/System/Library/Fonts/SFNS.ttf"


def load_tree():
    """The logo without its wordmark, trimmed to its ink (as make_icon.py does)."""
    logo = Image.open(LOGO).convert("RGBA")
    logo = logo.crop((0, 0, logo.width, 768))
    return logo.crop(logo.getchannel("A").point(lambda v: 255 if v > 16 else 0).getbbox())


def simple_tree(size, pears):
    """Flat pear tree for the smallest sizes; `pears` = (x, y, r) in fractions of `size`."""
    im = Image.new("RGBA", (size, size), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    s = size
    d.polygon([(0.44 * s, 0.60 * s), (0.56 * s, 0.60 * s), (0.60 * s, 0.97 * s), (0.74 * s, 1.0 * s),
               (0.26 * s, 1.0 * s), (0.40 * s, 0.97 * s)], fill=TRUNK)
    for cx, cy, r in ((0.50, 0.30, 0.30), (0.27, 0.46, 0.25), (0.73, 0.46, 0.25), (0.50, 0.52, 0.24)):
        d.ellipse([(cx - r) * s, (cy - r) * s, (cx + r) * s, (cy + r) * s], fill=LEAF)
    for cx, cy, r in pears:
        d.ellipse([(cx - 0.6 * r) * s, (cy - 1.5 * r) * s, (cx + 0.6 * r) * s, (cy - 0.1 * r) * s], fill=PEAR)
        d.ellipse([(cx - r) * s, (cy - r) * s, (cx + r) * s, (cy + r) * s], fill=PEAR)
    return im


def render(px):
    """The icon at px x px, drawn for that size."""
    k = W / px                                              # working pixels per output pixel
    small = px <= 32
    l, t, r, b = (v * U for v in PAGE)
    fold, rad = FOLD * U, RADIUS * U
    if small:                                               # crisp edges: snap the page to the pixel grid
        l, t, r, b = (round(v / k) * k for v in (l - 0.2 * k, t, r + 0.2 * k, b))
        fold = max(round(fold / k), 3 if px == 16 else 6) * k
        rad = k * (1.0 if px == 16 else 1.5)
    yy, xx = np.mgrid[0:W, 0:W]
    below = ((xx - (r - fold)) <= (yy - t))                 # the side of the fold line the page keeps

    m = Image.new("L", (W, W), 0)
    ImageDraw.Draw(m).rounded_rectangle([l, t, r - 1, b - 1], radius=rad, fill=255)
    page = Image.fromarray((np.array(m) * below).astype(np.uint8), "L")
    m = Image.new("L", (W, W), 0)
    ImageDraw.Draw(m).rounded_rectangle([r - fold, t, r - 1, t + fold - 1], radius=min(rad, fold / 3),
                                        fill=255, corners=(False, False, False, True))
    flap = Image.fromarray((np.array(m) * below).astype(np.uint8), "L")

    icon = Image.new("RGBA", (W, W), (0, 0, 0, 0))
    black = Image.new("RGBA", (W, W), (0, 0, 0, 255))
    # soft drop shadow (tighter at small sizes so it does not turn into a grey halo)
    for alpha, dy, blur in ((0.26, 10, 16), (0.22, 2, 3)) if not small else ((0.30, 0.5 * k / U, 0.45 * k / U),):
        sh = Image.new("L", (W, W), 0)
        sh.paste(page.point(lambda v: int(v * alpha)), (0, int(dy * U)))
        icon.alpha_composite(Image.composite(black, Image.new("RGBA", (W, W), (0, 0, 0, 0)),
                                             sh.filter(ImageFilter.GaussianBlur(blur * U))))
    # hairline outline so the white page holds on a white Finder background
    edge = page.filter(ImageFilter.MaxFilter(2 * int(0.35 * k if small else max(1.5 * U, 0.14 * k)) + 1))
    icon.paste(Image.new("RGBA", (W, W), (70, 90, 60, 255)), (0, 0), edge.point(lambda v: int(v * (0.70 if small else 0.34))))

    # the page: white with a breath of the app tile's cream/spring green towards the bottom
    icon.paste(vgrad(W, (255, 255, 255), (238, 246, 228)).convert("RGBA"), (0, 0), page)
    # fold: its shadow on the page, then the turned-over corner
    fs = Image.new("L", (W, W), 0)
    fs.paste(flap.point(lambda v: int(v * 0.45)), (int(-5 * U), int(9 * U)))
    fs = fs.filter(ImageFilter.GaussianBlur(max(9 * U, 0.3 * k)))
    fs = Image.fromarray((np.array(fs, int) * np.array(page, int) // 255).astype(np.uint8), "L")
    icon.paste(Image.new("RGBA", (W, W), (30, 60, 30, 255)), (0, 0), fs)
    d = np.clip(((xx - (r - fold)) + (t + fold - yy)) / (2 * fold), 0, 1)[..., None]   # 0 inner corner -> 1 crease
    g = (np.array([226, 236, 214.0]) * (1 - d) + np.array([250, 252, 246.0]) * d).astype(np.uint8)
    icon.paste(Image.fromarray(g, "RGB").convert("RGBA"), (0, 0), flap)
    icon.paste(Image.new("RGBA", (W, W), (90, 120, 80, 255)), (0, 0),
               Image.fromarray((np.array(flap.filter(ImageFilter.MaxFilter(2 * int(max(U, 0.1 * k) // 1) + 1)), int)
                                * np.array(page, int) // 255 * (0.5 if small else 0.30)).astype(np.uint8), "L"))
    icon.paste(Image.fromarray(g, "RGB").convert("RGBA"), (0, 0), flap)

    # the motif
    pw, ph, cx = r - l, b - t, (l + r) / 2
    label = px >= 256
    if small:
        side = round(pw * (0.80 if px == 16 else 0.78) / k) * k
        pears = ((0.36, 0.43, 0.105), (0.66, 0.36, 0.105)) if px == 16 else \
                ((0.30, 0.47, 0.085), (0.52, 0.30, 0.085), (0.72, 0.50, 0.085))
        tree = simple_tree(int(side), pears)
        tx = int(round((cx - side / 2) / k) * k)
        ty = int(round((t + ph * 0.60 - side / 2) / k) * k)
    else:
        logo = load_tree()
        h = ph * (0.60 if label else 0.66)
        w = logo.width * h / logo.height
        if w > pw * 0.86:
            w = pw * 0.86; h = logo.height * w / logo.width
        tree = logo.resize((round(w), round(h)), Image.LANCZOS)
        tx = round(cx - w / 2)
        ty = round(t + ph * (0.485 if label else 0.545) - h / 2)
        ts = Image.new("L", (W, W), 0)                       # contact shadow, as on the app tile
        ts.paste(tree.getchannel("A").point(lambda v: int(v * 0.20)), (tx, ty + int(6 * U)))
        icon.paste(Image.new("RGBA", (W, W), (20, 60, 20, 255)), (0, 0), ts.filter(ImageFilter.GaussianBlur(7 * U)))
    icon.alpha_composite(tree, (tx, ty))

    if label:
        font = ImageFont.truetype(FONT, int(64 * U))
        try:
            font.set_variation_by_name("Bold")
        except Exception:
            pass
        dr = ImageDraw.Draw(icon)
        text, track = "PEARTREE", 9 * U
        widths = [dr.textlength(c, font=font) for c in text]
        x = cx - (sum(widths) + track * (len(text) - 1)) / 2
        for c, cw in zip(text, widths):
            dr.text((x, b - 118 * U), c, font=font, fill=TRUNK + (235,))
            x += cw + track
    return icon.resize((px, px), Image.LANCZOS)


def main():
    with tempfile.TemporaryDirectory() as td:
        iset = Path(td) / "DocIcon.iconset"; iset.mkdir()
        cache = {}
        for pt in (16, 32, 128, 256, 512):
            for sc in (1, 2):
                px = pt * sc
                if px not in cache:
                    cache[px] = render(px)
                cache[px].save(iset / f"icon_{pt}x{pt}{'@2x' if sc == 2 else ''}.png")
        subprocess.run(["iconutil", "-c", "icns", str(iset), "-o", str(OUT)], check=True)
    if len(sys.argv) > 1:                                    # previews: doc_<px>.png into the given directory
        pdir = Path(sys.argv[1]); pdir.mkdir(parents=True, exist_ok=True)
        for px, im in cache.items():
            im.save(pdir / f"doc_{px}.png")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
