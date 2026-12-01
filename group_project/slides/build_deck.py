"""Build the three-questions slide deck.

Reads PNG figures and CSV tables exported by the Q1/Q2/Q3 notebooks and
assembles a short, non-wordy deck laid out on a 16:9 grid.
"""
import csv
from pathlib import Path

from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR

ROOT = Path(__file__).resolve().parent.parent          # group_project/
OUT = Path(__file__).resolve().parent / "three-questions.pptx"

W, H = Inches(13.333), Inches(7.5)
MARGIN = Inches(0.55)

NAVY = RGBColor(0x1B, 0x2A, 0x41)
GREY = RGBColor(0x5A, 0x5A, 0x5A)
ACCENT = RGBColor(0x00, 0x72, 0xB2)
GREEN = RGBColor(0x00, 0x9E, 0x73)
RED = RGBColor(0xD5, 0x5E, 0x00)

Q = {
    1: ROOT / "q1-community-composition",
    2: ROOT / "q2-ring-vs-systemic-genes",
    3: ROOT / "q3-community-type-vs-method",
}


# ---------------------------------------------------------------- helpers
def blank(prs):
    return prs.slides.add_slide(prs.slide_layouts[6])


def textbox(slide, text, left, top, width, height, size=18, bold=False,
            colour=NAVY, align=PP_ALIGN.LEFT, spacing=1.0):
    tb = slide.shapes.add_textbox(left, top, width, height)
    tf = tb.text_frame
    tf.word_wrap = True
    lines = text.split("\n")
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.text = line
        p.alignment = align
        p.line_spacing = spacing
        p.font.size = Pt(size)
        p.font.bold = bold
        p.font.color.rgb = colour
        p.font.name = "Calibri"
    return tb


def bullets(slide, items, left, top, width, height, size=17):
    tb = slide.shapes.add_textbox(left, top, width, height)
    tf = tb.text_frame
    tf.word_wrap = True
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.text = "\u2022  " + item
        p.font.size = Pt(size)
        p.font.color.rgb = NAVY
        p.font.name = "Calibri"
        p.space_after = Pt(9)
    return tb


def title_slide(prs, title, subtitle):
    s = blank(prs)
    bar = s.shapes.add_shape(1, Emu(0), Emu(0), W, Inches(0.16))
    bar.fill.solid(); bar.fill.fore_color.rgb = ACCENT; bar.line.fill.background()
    textbox(s, title, MARGIN, Inches(2.4), W - 2 * MARGIN, Inches(1.6), size=36, bold=True)
    textbox(s, subtitle, MARGIN, Inches(4.0), W - 2 * MARGIN, Inches(1.4), size=17, colour=GREY)
    return s


def section_slide(prs, number, question, big):
    s = blank(prs)
    bar = s.shapes.add_shape(1, Emu(0), Inches(0), W, H)
    bar.fill.solid(); bar.fill.fore_color.rgb = NAVY; bar.line.fill.background()
    textbox(s, f"Question {number}", MARGIN, Inches(2.0), W - 2 * MARGIN, Inches(0.6),
            size=16, colour=ACCENT, bold=True)
    textbox(s, question, MARGIN, Inches(2.7), W - 2 * MARGIN, Inches(1.8), size=30,
            bold=True, colour=RGBColor(0xFF, 0xFF, 0xFF))
    textbox(s, big, MARGIN, Inches(5.0), W - 2 * MARGIN, Inches(1.2), size=20,
            colour=RGBColor(0xC9, 0xD4, 0xE0))
    return s


def content_slide(prs, title, kicker=None):
    s = blank(prs)
    bar = s.shapes.add_shape(1, Emu(0), Emu(0), W, Inches(0.10))
    bar.fill.solid(); bar.fill.fore_color.rgb = ACCENT; bar.line.fill.background()
    textbox(s, title, MARGIN, Inches(0.28), W - 2 * MARGIN, Inches(0.6), size=24, bold=True)
    if kicker:
        textbox(s, kicker, MARGIN, Inches(0.92), W - 2 * MARGIN, Inches(0.4),
                size=13, colour=GREY)
    return s


def add_image(slide, path, left, top, max_w, max_h):
    """Place a picture scaled to fit inside the given box, keeping aspect ratio."""
    from PIL import Image
    if not path.exists():
        textbox(slide, f"[missing: {path.name}]", left, top, max_w, Inches(0.4),
                size=12, colour=RED)
        return None
    with Image.open(path) as im:
        iw, ih = im.size
    scale = min(max_w / iw, max_h / ih)
    pw, ph = int(iw * scale), int(ih * scale)
    return slide.shapes.add_picture(str(path), left, top, width=Emu(int(pw)), height=Emu(int(ph)))


def caption(slide, text, top=None):
    top = top if top is not None else H - Inches(1.05)
    textbox(slide, text, MARGIN, top, W - 2 * MARGIN, Inches(0.5), size=12, colour=GREY)


def stat_tiles(slide, tiles, top, height=Inches(1.25)):
    """tiles = [(big number, label), ...] laid out across the slide."""
    n = len(tiles)
    gap = Inches(0.25)
    total = W - 2 * MARGIN
    w = int((total - gap * (n - 1)) / n)
    for i, (big, label) in enumerate(tiles):
        left = MARGIN + i * (w + gap)
        box = slide.shapes.add_shape(1, left, top, w, height)
        box.fill.solid(); box.fill.fore_color.rgb = RGBColor(0xF2, 0xF5, 0xF8)
        box.line.color.rgb = RGBColor(0xD8, 0xE0, 0xE8)
        tf = box.text_frame; tf.word_wrap = True
        tf.margin_left = tf.margin_right = Inches(0.12)
        p = tf.paragraphs[0]; p.text = big; p.alignment = PP_ALIGN.CENTER
        p.font.size = Pt(26); p.font.bold = True; p.font.color.rgb = NAVY
        p2 = tf.add_paragraph(); p2.text = label; p2.alignment = PP_ALIGN.CENTER
        p2.font.size = Pt(12); p2.font.color.rgb = GREY


def read_csv(path):
    if not path.exists():
        return None
    with open(path, newline="") as f:
        return list(csv.reader(f))


def table_slide(prs, title, csv_path, caption_text=None, max_rows=9,
                col_widths=None, kicker=None, font_size=14):
    s = content_slide(prs, title, kicker)
    rows = read_csv(csv_path)
    if not rows:
        textbox(s, f"[missing table: {csv_path.name}]", MARGIN, Inches(1.6),
                W - 2 * MARGIN, Inches(0.5), size=13, colour=RED)
        return s
    header, body = rows[0], rows[1:max_rows + 1]
    n_rows, n_cols = len(body) + 1, len(header)
    top = Inches(1.55)
    row_h = Inches(0.40)
    height = row_h * n_rows
    width = W - 2 * MARGIN
    shape = s.shapes.add_table(n_rows, n_cols, MARGIN, top, width, height)
    tbl = shape.table
    for c in range(n_cols):
        tbl.columns[c].width = Inches((width / Emu(1)) / n_cols / 914400 * 914400) if False else int(width / n_cols)
        cell = tbl.cell(0, c)
        cell.text = header[c]
        cell.fill.solid(); cell.fill.fore_color.rgb = NAVY
        para = cell.text_frame.paragraphs[0]
        para.font.size = Pt(font_size); para.font.bold = True
        para.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
    for r, row in enumerate(body, start=1):
        for c, val in enumerate(row):
            cell = tbl.cell(r, c)
            cell.text = val
            cell.fill.solid()
            cell.fill.fore_color.rgb = RGBColor(0xFA, 0xFB, 0xFC) if r % 2 else RGBColor(0xFF, 0xFF, 0xFF)
            para = cell.text_frame.paragraphs[0]
            para.font.size = Pt(font_size)
            para.font.color.rgb = NAVY
    if caption_text:
        caption(s, caption_text, top=top + height + Inches(0.2))
    return s


def figure_slide(prs, title, img, caption_text, kicker=None, bullets_text=None):
    s = content_slide(prs, title, kicker)
    if bullets_text:
        pic = add_image(s, img, MARGIN, Inches(1.45), Inches(7.8), Inches(4.95))
        bullets(s, bullets_text, MARGIN + Inches(8.15), Inches(1.5),
                W - MARGIN * 2 - Inches(8.0), Inches(4.6), size=15)
    else:
        pic = add_image(s, img, MARGIN, Inches(1.45), W - 2 * MARGIN, Inches(4.95))
    top = (pic.top + pic.height + Inches(0.10)) if pic is not None else H - Inches(1.0)
    caption(s, caption_text, top=top)
    return s


# ---------------------------------------------------------------- deck
prs = Presentation()
prs.slide_width, prs.slide_height = W, H

# 1 title
title_slide(prs,
    "Three questions for the group B\ncontraception dataset",
    "Do contraceptive methods differ in the vaginal microbiome, and does the\n"
    "host's gene expression follow the method or the community?\n\n"
    "93 participants · pill 28 · injectable 39 · ring 26 · one visit each")

# 2 design
s = content_slide(prs, "The design in one slide")
stat_tiles(s, [("93", "participants"), ("3", "methods"),
               ("220", "bacterial species"), ("14,226", "host genes"),
               ("15", "cytokines")], Inches(1.5))
bullets(s, [
    "Two count tables, same samples: microbiome (species × samples) and host RNA-seq (genes × samples).",
    "Ring delivers hormone locally; pill and injectable act systemically — that is the contrast of interest.",
    "Grouping is always defined from the metadata and tested on a different table (never the same one).",
    "Raw counts only for DESeq2. Sample order verified before every test.",
], MARGIN, Inches(3.3), W - 2 * MARGIN, Inches(3.2), size=17)
caption(s, "A single visit per person means every finding here is an association, never a cause.")

# ---- Q1
section_slide(prs, 1, "Do the three contraceptive methods differ in\ncommunity composition?",
              "Answer: no.  R² = 3.3%,  p ≈ 0.11")

figure_slide(prs, "The communities do not separate by method",
    Q[1] / "figures/q1_fig1_ordination.png",
    "Bray–Curtis PCoA. Each point is one participant; dashed ellipses are 95%. "
    "Panel B is a sanity check that the map can separate groups at all.",
    kicker="Figure 1 · ordination",
    bullets_text=[
        "Left: the three arms overlap, ellipses on top of each other.",
        "Right: the same map separates BV status cleanly.",
        "So the overlap on the left is not a failure of the method.",
        "An ordination is a picture, not a test — hence PERMANOVA.",
    ])

table_slide(prs, "The answer holds under every reasonable choice",
    Q[1] / "tables/q1_table1_permanova.csv",
    "PERMANOVA with 9,999 permutations. Bootstrap 95% CI for the arm R²: 2.7–9.3%.",
    kicker="Table 1 · methodology",
    max_rows=6, font_size=13)

figure_slide(prs, "No pairwise difference survives correction",
    Q[1] / "figures/q1_fig2_robustness.png",
    "Effect size (R²) and PERMANOVA p-value for each analysis choice. For reference, the "
    "Nugent score explains 21.4% — far off this scale, and not a rival explanation because "
    "BV is read off the same bacteria.",
    kicker="Figure 2 · robustness")

# ---- Q2
section_slide(prs, 2, "Does the ring differ from the systemic\nmethods in host gene expression?",
              "Answer: yes, modestly.  165 genes at FDR < 5%")

figure_slide(prs, "165 genes differ, but the split is subtle",
    Q[2] / "figures/q2_fig1_pca.png",
    "PCA of variance-stabilised expression; 95% ellipses. Groups overlap heavily — "
    "the per-gene test, not the picture, carries the result.",
    kicker="Figure 1 · global structure")

figure_slide(prs, "Cell-cycle programmes rank above immune ones",
    Q[2] / "figures/q2_fig5_gsea.png",
    "Hallmark gene-set enrichment on the ring-vs-systemic ranking (fgsea). "
    "Positive = higher in ring users. The first version claimed an 'immune signature' without testing it.",
    kicker="Figure 5 · what the genes do")

table_slide(prs, "Effect sizes are modest, and depend on a few samples",
    Q[2] / "tables/q2_table3_effect_sizes.csv",
    "BPIFA1 is the top hit, but it is 9–36× higher depending on estimator and samples — "
    "not the flat '40×' reported first time.",
    kicker="Table 3 · effect sizes",
    max_rows=5, font_size=13)

table_slide(prs, "How much survives adjustment",
    Q[2] / "tables/q2_table5_models.csv",
    "Batch adjustment matters (235 → 165). STI is reported as a sensitivity model, "
    "giving the conservative floor of 70 genes.",
    kicker="Table 5 · models",
    max_rows=4, font_size=13)

# ---- Q3
section_slide(prs, 3, "Does community type explain more than\nthe method does?",
              "Answer: no.  The 3× advantage does not survive testing")

figure_slide(prs, "Two community types, and the genes that follow them",
    Q[3] / "figures/q3_fig1_pca.png",
    "PCA coloured by community type (left) and method (right); 95% ellipses. "
    "Both overlap — neither grouping splits the transcriptome cleanly.",
    kicker="Figure 1 · the two groupings")

table_slide(prs, "The type gene list does not replicate",
    Q[3] / "tables/q3_table6_rank_replication.csv",
    "A batch-stratified rank test confirms 15 of 165 method genes — but 0 of the 535 "
    "community-type genes. Prefer the list that survives the weaker test.",
    kicker="Table 6 · replication",
    max_rows=3, font_size=13)

figure_slide(prs, "On threshold-free measures, the two are tied",
    Q[3] / "figures/q3_fig3_comparison.png",
    "Per-gene R² and PERMANOVA R² for community type vs method. Counting significant "
    "genes (535 vs 165) is not a measure of explanatory power.",
    kicker="Figure 3 · fair comparison")

# ---- wrap
s = content_slide(prs, "What the three questions say together")
bullets(s, [
    "The bacterial community is not visibly shaped by the contraceptive method (3.3% of variation, p ≈ 0.11).",
    "The host tissue does respond to the method, modestly: 165 genes, cell-cycle and immune programmes up in ring users.",
    "A microbiome grouping produces more DESeq2 hits (535), but they do not replicate and vanish when the community is treated as a continuum.",
    "So the transcriptome tracks the method more reliably than it tracks a crude community label.",
], MARGIN, Inches(1.5), W - 2 * MARGIN, Inches(3.0), size=18)

band = s.shapes.add_shape(1, MARGIN, Inches(5.15), W - 2 * MARGIN, Inches(0.95))
band.fill.solid(); band.fill.fore_color.rgb = RGBColor(0xE8, 0xF1, 0xF8)
band.line.color.rgb = ACCENT
btf = band.text_frame; btf.word_wrap = True; btf.vertical_anchor = MSO_ANCHOR.MIDDLE
bp = btf.paragraphs[0]
bp.text = "Contraceptive method barely touches the microbiome, but it does leave a mark on the host's gene expression."
bp.font.size = Pt(17); bp.font.bold = True; bp.font.color.rgb = NAVY
bp.alignment = PP_ALIGN.CENTER

s2 = content_slide(prs, "Limitations worth stating out loud")
bullets(s2, [
    "One visit per person: association, not causation.",
    "Route is confounded with hormone class (ring = etonogestrel/EE; injectable = typically DMPA).",
    "The ring effect differs between sequencing batches (310 interaction genes).",
    "Community clustering is weak (silhouette 0.27–0.34) and the result depends on the cut-point.",
    "Cytokines are in the dataset but were not used here — an obvious next step.",
], MARGIN, Inches(1.5), W - 2 * MARGIN, Inches(3.6), size=17)

prs.save(OUT)
print("saved", OUT, "with", len(prs.slides.__iter__.__self__._sldIdLst), "slides")
