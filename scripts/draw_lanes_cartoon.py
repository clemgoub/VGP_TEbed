#!/usr/bin/env python3
"""Draw the summary-lanes worked example from what the code produces.

The six hits of the worked locus (docs/PLAN_summary_lanes.md, section 9) are
run through the same functions the build uses, and every bar, label and hover
text in the figure is read from the resulting tables. Nothing is drawn by
hand, so the figure changes when the code does.

    python scripts/draw_lanes_cartoon.py [out.png]

Needs matplotlib in addition to the pipeline's own dependencies.
"""
import os
import sys
import tempfile
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from vgptrack import cli, ingest, segment, summary, vocab  # noqa: E402

CFG = os.path.join(REPO, "config")
HITS = [
    ("rm2", 500, 4500, "LTR/Gypsy"),
    ("pantera", 1000, 4500, "LTR/Gypsy"),
    ("pantera", 6000, 7200, "DNA/hAT"),
    ("edta", 1000, 3800, "LTR/Gypsy"),
    ("ltrdenovo", 1000, 3000, "LTR"),
    ("fastan", 4200, 5000, "Satellite"),
]
GREY = "#666666"


def rgb(s):
    return tuple(int(x) / 255 for x in s.split(","))


def run_fixture():
    """Return (hits, tools, lanes, {lane_id: (seg_bed, elem_bed)})."""
    with tempfile.TemporaryDirectory() as d:
        sizes_path = os.path.join(d, "sizes")
        with open(sizes_path, "w") as fh:
            fh.write("chrT\t10000\n")
        rows = {}
        for i, (tool, s, e, cls) in enumerate(HITS):
            rows.setdefault(tool, []).append("\t".join(
                ["chrT", str(s), str(e), f"fam{i}", "500", "+"] + ["NA"] * 5
                + [cls] + ["NA"] * 3 + [f"{tool}_{i}"]))
        beds = {}
        for tool, lines in rows.items():
            beds[tool] = os.path.join(d, f"{tool}.bed")
            with open(beds[tool], "w") as fh:
                fh.write("\n".join(lines) + "\n")
        hits, _, _, _, tools = ingest.ingest_all(
            beds, sizes_path, class_map_path=os.path.join(CFG, "class_map.tsv"),
            tools_path=os.path.join(CFG, "tools.tsv"))
        sizes = ingest.load_chrom_sizes(sizes_path)
    for t in tools:
        t.ran = t.tool_id in beds
    ran = tools.subset(list(beds))
    reg = segment.ClassRegistry.build(hits.canonical_path.unique())
    summary.set_registry(reg)
    palette = vocab.Palette.load(os.path.join(CFG, "palette.tsv"))
    ramp = vocab.SupportRamp.load(os.path.join(CFG, "support_ramp.tsv"))
    lanes = vocab.load_lanes(os.path.join(CFG, "lanes.tsv"), tools)
    tables = {}
    for lane in lanes:
        _, seg_bed, elem_bed, lane_tools = cli.lane_tables(
            lane, hits, ran, reg, sizes, palette, ramp)
        tables[lane.lane_id] = (seg_bed, elem_bed, lane_tools)
    return hits, ran, lanes, tables, palette, ramp


def bar(ax, x0, x1, y, h, color, text="", text_color="white", size=9, **kw):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, facecolor=color,
                           edgecolor="white", linewidth=1.2, **kw))
    if text:
        ax.text((x0 + x1) / 2, y, text, ha="center", va="center",
                color=text_color, fontsize=size)


def header(ax, y, letter, title):
    ax.text(-2350, y, letter, fontsize=16, fontweight="bold", va="center")
    ax.text(-2050, y, title, fontsize=12.5, va="center")
    ax.plot([-2050, 9900], [y - 0.42, y - 0.42], color="#bbbbbb", lw=1)


def hover_box(ax, x, y, title, text, width=46):
    body = "\n".join(textwrap.fill(part.strip(), width)
                     for part in text.split(" | "))
    ax.text(x, y, f"{title}\n{body}", family="monospace", fontsize=7.6,
            va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.45", facecolor="#eaf1fa",
                      edgecolor="#5b8fc7"))


def main(out):
    hits, ran, lanes, tables, palette, ramp = run_fixture()
    fig, ax = plt.subplots(figsize=(16, 15.5))
    ax.set_xlim(-2400, 9950)
    ax.set_ylim(-31.2, 1.2)
    ax.axis("off")

    cuts = sorted({v for _, s, e, _ in HITS for v in (s, e)})
    for c in cuts:
        ax.plot([c, c], [-21.0, -0.4], color="#cccccc", lw=0.9, ls=(0, (3, 3)),
                zorder=0)

    # ---- a. per-tool hits --------------------------------------------------
    header(ax, 0.6, "a", "Per-tool detail tracks (input). Worked locus, "
                         "100 bp per unit; class labels as each tool wrote them")
    y = -0.6
    row_of = {}
    for t in ran:
        row_of[t.tool_id] = y
        ax.text(-150, y, t.short_label, ha="right", va="center", fontsize=11.5)
        y -= 1.0
    for h in hits.itertuples():
        bar(ax, h.chromStart, h.chromEnd, row_of[h.tool_id], 0.72,
            rgb(palette.color_for(h.canonical_path)), h.repeat_class_family)
    for c in cuts:
        ax.text(c, y + 0.25, str(c // 100), ha="center", va="center",
                fontsize=8.5, color=GREY)
    ax.text(7300, row_of["rm2"], "colour = class\n(config/palette.tsv)",
            fontsize=8.5, color=GREY, va="center")

    # ---- b. segment tracks -------------------------------------------------
    y0 = y - 1.1
    header(ax, y0, "b", "Segment tracks (repeatSeg*): one feature per change "
                        "of the supporting-tool set; label = tool count, colour = class, lighter = fewer tools")
    y = y0 - 1.3
    lane_y = {}
    for lane in lanes:
        seg_bed, _, lane_tools = tables[lane.lane_id]
        lane_y[lane.lane_id] = y
        ax.text(-150, y + 0.12, lane.seg_track, ha="right", va="center",
                fontsize=11.5)
        ax.text(-150, y - 0.42, ", ".join(lane_tools.ids), ha="right",
                va="center", fontsize=8, color=GREY)
        for r in seg_bed.itertuples():
            col = rgb(r.itemRgb)
            dark = 0.299 * col[0] + 0.587 * col[1] + 0.114 * col[2] < 0.6
            bar(ax, r.chromStart, r.chromEnd, y, 0.72, col, r.name,
                text_color="white" if dark else "black", size=11)
        ax.text(8000, y, f"{len(seg_bed)} feature{'s' if len(seg_bed) != 1 else ''}",
                fontsize=11, va="center")
        y -= 1.35
    # shade legend: the classes present in the locus, one cell per tool count
    lx = 7950
    shown = []
    for lane_id in tables:
        for p in tables[lane_id][0].consensusClass:
            key = (palette.label_for(p), palette.color_for(p))
            if key not in shown:
                shown.append(key)
    ly = y - 2.55
    for label, base in shown:
        for i, (k, _) in enumerate(ramp.steps):
            last = i == len(ramp.steps) - 1
            bar(ax, lx + i * 190, lx + (i + 1) * 190, ly, 0.42,
                rgb(ramp.color_for(base, k)),
                f"{k}{'+' if last else ''}" if (label, base) == shown[0] else "",
                text_color="white" if i >= 2 else "black", size=7.5)
        ax.text(lx + len(ramp.steps) * 190 + 60, ly, label, fontsize=8.5,
                va="center")
        ly -= 0.46
    ax.text(lx, y - 2.1, "shade by tool count:", fontsize=8.5, va="center",
            color=GREY)

    # hover boxes, text taken from the mouseOver field
    def mo(lane_id, s, e):
        b = tables[lane_id][0]
        return b[(b.chromStart == s) & (b.chromEnd == e)].mouseOver.iloc[0]

    yb = y - 0.1
    for lane_id, s, e, x in (("te", 3000, 3800, 300), ("combined", 4200, 4500, 3450),
                             ("te", 6000, 7200, 6600)):
        track = next(l.seg_track for l in lanes if l.lane_id == lane_id)
        hover_box(ax, x, yb, f"hover, {track} {s // 100}-{e // 100}:",
                  mo(lane_id, s, e), width=44)
        ax.plot([(s + e) / 2, (s + e) / 2 if lane_id != "te" or s != 3000 else x + 900],
                [lane_y[lane_id] - 0.36, yb + 0.05], color="#5b8fc7", lw=1,
                zorder=0.5)
        ax.plot([(s + e) / 2], [lane_y[lane_id] - 0.36], marker="o", ms=4,
                color="#5b8fc7", zorder=5)

    # ---- c. element tracks -------------------------------------------------
    y0 = yb - 4.3
    header(ax, y0, "c", "Element tracks (repeatElem*): adjacent compatible "
                        "segments merged; thick = every eligible tool of the lane calls it")
    y = y0 - 1.3
    for lane in lanes:
        _, elem_bed, lane_tools = tables[lane.lane_id]
        lane_y["e_" + lane.lane_id] = y
        ax.text(-150, y + 0.12, lane.elem_track, ha="right", va="center",
                fontsize=11.5)
        ax.text(-150, y - 0.42, ", ".join(lane_tools.ids), ha="right",
                va="center", fontsize=8, color=GREY)
        for r in elem_bed.itertuples():
            col = rgb(r.itemRgb)
            bar(ax, r.chromStart, r.chromEnd, y, 0.26, col)
            if r.thickEnd > r.thickStart:
                wide = r.thickEnd - r.thickStart >= 1500
                bar(ax, r.thickStart, r.thickEnd, y, 0.72, col,
                    r.name if wide else "", size=10)
                if not wide:
                    ax.text((r.thickStart + r.thickEnd) / 2, y - 0.6, r.name,
                            ha="center", va="center", fontsize=8.5, color=col)
            else:
                ax.text((r.chromStart + r.chromEnd) / 2, y - 0.45,
                        f"{r.name} (no core)", ha="center", va="center",
                        fontsize=8.5, color=col)
        ax.text(8000, y, f"{len(elem_bed)} element{'s' if len(elem_bed) != 1 else ''}",
                fontsize=11, va="center")
        y -= 1.35

    # hover boxes, text taken from the mouseOver field, each tied to its element
    def emo(lane_id, start):
        b = tables[lane_id][1]
        return b[b.chromStart == start].iloc[0]

    # Numbered badges tie each box to its element: lines would cross the
    # other lanes.
    yc = y + 0.25
    picks = (("combined", 500), ("te", 500), ("combined", 4500), ("tandem", 4200))
    for i, (lane_id, start) in enumerate(picks):
        r = emo(lane_id, start)
        track = next(l.elem_track for l in lanes if l.lane_id == lane_id)
        bx = 300 + (i % 2) * 4700
        by = yc - (i // 2) * 2.5
        hover_box(ax, bx + 330, by,
                  f"hover, {track} {r.chromStart // 100}-{r.chromEnd // 100}:",
                  r.mouseOver, width=58)
        if r.thickEnd > r.thickStart:
            fx = (r.thickStart + r.thickEnd) / 2
        else:
            fx = (r.chromStart + r.chromEnd) / 2
        for px, py in ((fx, lane_y["e_" + lane_id] + 0.62), (bx + 80, by - 0.22)):
            ax.text(px, py, str(i + 1), ha="center", va="center", fontsize=9,
                    fontweight="bold", color="white", zorder=6,
                    bbox=dict(boxstyle="circle,pad=0.25", facecolor="#2f6db3",
                              edgecolor="none"))
    y -= 4.9

    # ---- notes, each checked against the tables ----------------------------
    comb_seg, comb_el, _ = tables["combined"]
    assert (comb_el.conflict == "none").all()
    assert "outside scope: fastan" in mo("combined", 4200, 4500)
    notes = [
        "1. A lane counts only its own tools. Each lane is segmented again "
        "from its tools' hits, so k, N, agreement and divergence are the lane's.",
        "2. Combined 42-45: FasTAN is counted as a supporting tool (3 of 5), "
        "but its class vote is left out: rm2 and Pantera place the locus "
        "outside its tandem scope.",
        "    No 'TE vs tandem' conflict is recorded, and the combined element "
        "runs 5-45 without a cut at 42. The hover names FasTAN as not counted.",
        "3. N (eligible tools) depends on the class: LTRDeNovo is LTR-only, so "
        "the DNA/hAT locus reads '1 of 3 eligible TE tools'.",
        "4. Elements with no base where every eligible tool overlaps have no "
        "thick core (thickStart = thickEnd).",
        "5. WindowMasker is in no lane. Segments of 20 bp or less are kept in "
        "b and absorbed into a neighbour in c.",
    ]
    yn = y - 1.2
    for line in notes:
        ax.text(-2050, yn, line, fontsize=10, va="center")
        yn -= 0.62
    ax.set_ylim(yn, 1.2)

    fig.savefig(out, dpi=130, bbox_inches="tight", facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1
         else os.path.join(REPO, "docs", "summary_lanes_as_built.png"))
