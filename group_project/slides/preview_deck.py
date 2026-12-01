"""Approximate PPTX renderer for visual checking (no LibreOffice available).

Draws each slide to PNG: shapes filled, pictures pasted, tables gridded, text
wrapped at the true box width. Also reports text that overflows its box, which
is the main risk when building slides programmatically.
"""
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from pptx import Presentation
from pptx.util import Emu

FONT_DIR = Path("/opt/quarto/share/formats/revealjs/reveal/dist/theme/fonts/source-sans-pro")
REG = FONT_DIR / "source-sans-pro-regular.ttf"
BOLD = FONT_DIR / "source-sans-pro-semibold.ttf"

PX_W = 1600


PT_TO_PX = 1.0 / 72.0 * 120.0   # 120 px per inch at PX_W=1600 for a 13.33in slide


def font(size_pt, bold=False, scale=1.0):
    px = max(6, int(size_pt * PT_TO_PX * scale))
    return ImageFont.truetype(str(BOLD if bold else REG), px)


def shape_rgb(shape):
    try:
        if shape.fill.type == 1:  # solid
            return tuple(shape.fill.fore_color.rgb)
    except Exception:
        pass
    return None


def wrap(draw, text, fnt, max_px):
    words = text.split()
    if not words:
        return [""]
    lines, cur = [], words[0]
    for w in words[1:]:
        trial = cur + " " + w
        if draw.textlength(trial, font=fnt) <= max_px:
            cur = trial
        else:
            lines.append(cur)
            cur = w
    lines.append(cur)
    return lines


def render_slide(slide, slide_w, slide_h, out, index):
    scale = PX_W / slide_w
    px_h = int(slide_h * scale)
    img = Image.new("RGB", (PX_W, px_h), "white")
    d = ImageDraw.Draw(img)
    problems = []

    def box(sh):
        return (int(sh.left * scale), int(sh.top * scale),
                int((sh.left + sh.width) * scale), int((sh.top + sh.height) * scale))

    for sh in slide.shapes:
        x0, y0, x1, y1 = box(sh)

        if sh.shape_type == 13:  # picture
            try:
                with open(sh.image.blob and __import__("io").BytesIO(sh.image.blob)) as _:
                    pass
            except Exception:
                pass
            import io
            im = Image.open(io.BytesIO(sh.image.blob)).convert("RGB")
            im = im.resize((max(1, x1 - x0), max(1, y1 - y0)), Image.LANCZOS)
            img.paste(im, (x0, y0))
            continue

        rgb = shape_rgb(sh)
        if rgb is not None and sh.shape_type != 17:
            d.rectangle([x0, y0, x1, y1], fill=rgb,
                        outline=tuple(sh.line.color.rgb) if sh.line.fill.type == 1 else None)

        if sh.has_table:
            tbl = sh.table
            rows, cols = len(tbl.rows), len(tbl.columns)
            rh = (y1 - y0) / max(rows, 1)
            for r in range(rows):
                for c in range(cols):
                    cell = tbl.cell(r, c)
                    cx0 = x0 + int((x1 - x0) * c / cols)
                    cx1 = x0 + int((x1 - x0) * (c + 1) / cols)
                    cy0, cy1 = y0 + int(r * rh), y0 + int((r + 1) * rh)
                    try:
                        if cell.fill.type == 1:
                            d.rectangle([cx0, cy0, cx1, cy1], fill=tuple(cell.fill.fore_color.rgb))
                    except Exception:
                        pass
                    d.rectangle([cx0, cy0, cx1, cy1], outline=(200, 200, 200))
                    p = cell.text_frame.paragraphs[0]
                    sz = p.font.size.pt if p.font.size else 12
                    bold = bool(p.font.bold)
                    fnt = font(sz, bold)
                    col = (30, 30, 30)
                    try:
                        if p.font.color and p.font.color.rgb is not None:
                            col = tuple(p.font.color.rgb)
                    except Exception:
                        pass
                    txt = cell.text or ""
                    lines = wrap(d, txt, fnt, cx1 - cx0 - 8)
                    ty = cy0 + 4
                    for ln in lines[:2]:
                        d.text((cx0 + 4, ty), ln, font=fnt, fill=col)
                        ty += int(sz * PT_TO_PX * 1.5)
            continue

        if sh.has_text_frame and sh.text_frame.text.strip():
            ty = y0
            for p in sh.text_frame.paragraphs:
                txt = p.text
                if not txt.strip():
                    ty += int(10 * PT_TO_PX)
                    continue
                sz = p.font.size.pt if p.font.size else 18
                bold = bool(p.font.bold)
                fnt = font(sz, bold)
                col = (27, 42, 65)
                try:
                    if p.font.color and p.font.color.rgb is not None:
                        col = tuple(p.font.color.rgb)
                except Exception:
                    pass
                lines = wrap(d, txt, fnt, x1 - x0)
                lh = int(sz * PT_TO_PX * 1.45)
                for ln in lines:
                    d.text((x0, ty), ln, font=fnt, fill=col)
                    ty += lh
                ty += int(4 * PT_TO_PX)
            if ty > y1 + 6:
                problems.append("text overflows box by %d px: %r" %
                                (ty - y1, sh.text_frame.text[:45]))

    img.save(out)
    return problems


def main(path, outdir):
    prs = Presentation(path)
    outdir = Path(outdir)
    outdir.mkdir(exist_ok=True, parents=True)
    all_problems = {}
    for i, slide in enumerate(prs.slides, 1):
        out = outdir / ("slide-%02d.png" % i)
        probs = render_slide(slide, prs.slide_width, prs.slide_height, out, i)
        if probs:
            all_problems[i] = probs
    print("rendered %d slides to %s" % (len(prs.slides._sldIdLst), outdir))
    if all_problems:
        print("\nPotential overflow:")
        for k, v in all_problems.items():
            for p in v:
                print("  slide %d: %s" % (k, p))
    else:
        print("no text overflow detected")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
