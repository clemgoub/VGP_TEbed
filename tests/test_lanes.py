"""Summary lanes: segment and element tables per lane.

The cartoon fixture is the one drawn in docs/summary_track_current_vs_target.png
and specified in docs/PLAN_summary_lanes.md section 9. Units are 100 bp on one
10 kb sequence.
"""
import os
import sys

import pandas as pd
import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from vgptrack import bigfiles, cli, ingest, segment, simulate, summary, vocab  # noqa: E402

CFG = os.path.join(REPO, "config")

CARTOON = [
    ("rm2", 500, 4500, "LTR/Gypsy"),
    ("pantera", 1000, 4500, "LTR/Gypsy"),
    ("pantera", 6000, 7200, "DNA/hAT"),
    ("edta", 1000, 3800, "LTR/Gypsy"),
    ("ltrdenovo", 1000, 3000, "LTR"),
    ("fastan", 4200, 5000, "Satellite"),
]


def build_tables(tmp_path, hits_spec, segment_split="mask+colour"):
    """Run *hits_spec* [(tool, start, end, class)] through every default lane.

    Returns {lane_id: (seg_l, seg_bed, elem_bed, lane_tools)}.
    """
    sizes_path = tmp_path / "sizes"
    sizes_path.write_text("chrT\t10000\n")
    rows = {}
    for i, (tool, start, end, cls) in enumerate(hits_spec):
        rows.setdefault(tool, []).append("\t".join(
            ["chrT", str(start), str(end), f"fam{i}", "500", "+"] + ["NA"] * 5
            + [cls] + ["NA"] * 3 + [f"{tool}_{i}"]))
    beds = {}
    for tool, lines in rows.items():
        p = tmp_path / f"{tool}.bed"
        p.write_text("\n".join(lines) + "\n")
        beds[tool] = str(p)
    hits, _, _, _, tools = ingest.ingest_all(
        beds, str(sizes_path), class_map_path=os.path.join(CFG, "class_map.tsv"),
        tools_path=os.path.join(CFG, "tools.tsv"))
    for t in tools:
        t.ran = t.tool_id in beds
    ran = tools.subset(list(beds))
    reg = segment.ClassRegistry.build(hits.canonical_path.unique())
    summary.set_registry(reg)
    sizes = ingest.load_chrom_sizes(str(sizes_path))
    palette = vocab.Palette.load(os.path.join(CFG, "palette.tsv"))
    ramp = vocab.SupportRamp.load(os.path.join(CFG, "support_ramp.tsv"))
    out = {}
    for lane in vocab.load_lanes(os.path.join(CFG, "lanes.tsv"), tools):
        out[lane.lane_id] = cli.lane_tables(lane, hits, ran, reg, sizes, palette,
                                            ramp, segment_split=segment_split)
    return out


def seg_list(bed):
    return [f"{s}-{e}:{n}" for s, e, n in zip(bed.chromStart, bed.chromEnd, bed.name)]


def hover(bed, start, end):
    row = bed[(bed.chromStart == start) & (bed.chromEnd == end)]
    assert len(row) == 1, f"no single feature at {start}-{end}"
    return row.mouseOver.iloc[0]


@pytest.fixture
def cartoon(tmp_path):
    return build_tables(tmp_path, CARTOON)


# ---- segments ---------------------------------------------------------------

def test_cartoon_segments_te(cartoon):
    assert seg_list(cartoon["te"][1]) == [
        "500-1000:1", "1000-3000:4", "3000-3800:3", "3800-4500:2", "6000-7200:1"]


def test_cartoon_segments_tandem(cartoon):
    assert seg_list(cartoon["tandem"][1]) == ["4200-5000:1"]


def test_cartoon_segments_combined(cartoon):
    assert seg_list(cartoon["combined"][1]) == [
        "500-1000:1", "1000-3000:4", "3000-3800:3", "3800-4200:2",
        "4200-4500:3", "4500-5000:1", "6000-7200:1"]


def test_cartoon_hovers_te(cartoon):
    te = cartoon["te"][1]
    assert hover(te, 3000, 3800).startswith(
        "3 of 4 eligible TE tools · agree to superfamily")
    assert hover(te, 6000, 7200).startswith("1 of 3 eligible TE tools")


def test_segment_colour_is_class_shaded_by_count(cartoon):
    te = cartoon["te"][1]
    ramp = vocab.SupportRamp.load(os.path.join(CFG, "support_ramp.tsv"))
    palette = vocab.Palette.load(os.path.join(CFG, "palette.tsv"))
    assert list(te.itemRgb) == [
        ramp.color_for(palette.color_for(p), int(n))
        for p, n in zip(te.consensusClass, te.name)]
    # one class, four counts: four shades, lighter with fewer tools
    ltr = te[te.consensusClass.str.contains("LTR")].drop_duplicates("name")
    blue = {int(n): int(c.split(",")[0]) for n, c in zip(ltr.name, ltr.itemRgb)}
    assert blue[1] > blue[2] > blue[3] > blue[4]
    # the DNA element keeps its own hue
    dna = te[te.chromStart == 6000].itemRgb.iloc[0]
    assert dna == ramp.color_for(palette.color_for("repeat:TE:ClassII:TIR:hAT"), 1)


def test_full_shade_is_the_element_colour():
    ramp = vocab.SupportRamp.load(os.path.join(CFG, "support_ramp.tsv"))
    assert ramp.color_for("31,119,180", 99) == "31,119,180"


def test_segments_are_full_height(cartoon):
    te = cartoon["te"][1]
    assert (te.thickStart == te.chromStart).all() and (te.thickEnd == te.chromEnd).all()


# ---- elements ---------------------------------------------------------------

def test_cartoon_elements_te(cartoon):
    el = cartoon["te"][2]
    got = list(zip(el.chromStart, el.chromEnd, el.thickStart, el.thickEnd))
    assert got == [(500, 4500, 1000, 3000), (6000, 7200, 6000, 6000)]
    assert (el.conflict == "none").all()


def test_cartoon_elements_tandem(cartoon):
    el = cartoon["tandem"][2]
    assert list(zip(el.chromStart, el.chromEnd)) == [(4200, 5000)]


def test_element_flag_uses_lane_tool_count(cartoon):
    # ltrdenovo cannot call a DNA transposon, so 3 of the lane's 4 tools can.
    el = cartoon["te"][2]
    flags = el[el.chromStart == 6000]["flags"].iloc[0]
    assert "only 3 of 4 tools can call this class" in flags


# ---- scope gating in the combined lane --------------------------------------
# At 4200-4500 rm2 and pantera say LTR/Gypsy and fastan says Satellite.
# resolve_agreement records no conflict: fastan is a tandem-scope tool, the
# homology tools place the locus outside its scope, and its class vote is left
# out. The hover names it, and the element is not split at 4200.

def test_cartoon_combined_scope_gating(cartoon):
    el = cartoon["combined"][2]
    assert list(zip(el.chromStart, el.chromEnd, el.thickStart, el.thickEnd)) == [
        (500, 4500, 1000, 3000), (4500, 5000, 4500, 4500), (6000, 7200, 6000, 6000)]
    h = hover(cartoon["combined"][1], 4200, 4500)
    assert h.startswith("3 of 5 eligible tools · agree to superfamily; "
                        "not counted, outside scope: fastan")
    assert "fastan:tandem" in h
    assert (el.conflict == "none").all()


# ---- conflicts, coalescing, checks -----------------------------------------

def test_homology_tandem_call_conflicts_inside_te_lane(tmp_path):
    # Lane membership is by tool, so rm2's Simple_repeat call stays in the TE
    # lane and disputes pantera's LTR call there.
    t = build_tables(tmp_path, [("rm2", 100, 400, "Simple_repeat"),
                                ("pantera", 100, 400, "LTR/Gypsy")])
    assert "disagree at TE vs tandem" in hover(t["te"][1], 100, 400)
    assert t["te"][1].itemRgb.iloc[0] == summary.CONFLICT_RGB
    assert t["te"][2].conflict.iloc[0] == "TE vs tandem"
    assert len(t["tandem"][1]) == 0


def test_segments_cut_where_the_class_colour_changes(tmp_path):
    # one tool throughout, so the tool set never changes; LINE is green and
    # LTR is blue in the palette
    spec = [("rm2", 100, 300, "LINE/L1"), ("rm2", 300, 500, "LTR/Gypsy")]
    (tmp_path / "a").mkdir()
    cut = build_tables(tmp_path / "a", spec)
    assert seg_list(cut["te"][1]) == ["100-300:1", "300-500:1"]
    assert cut["te"][1].itemRgb.nunique() == 2
    assert summary.check_lane(*cut["te"]) == []
    (tmp_path / "b").mkdir()
    joined = build_tables(tmp_path / "b", spec, segment_split="mask")["te"][1]
    assert seg_list(joined) == ["100-500:1"]
    assert joined.perToolClass.iloc[0] == "rm2:LINE/L1 > LTR/Gypsy"


def test_same_colour_class_changes_are_folded(tmp_path):
    # Gypsy and Copia are both LTR blue: no cut in the default mode
    spec = [("rm2", 100, 300, "LTR/Gypsy"), ("rm2", 300, 500, "LTR/Copia")]
    (tmp_path / "a").mkdir()
    mask = build_tables(tmp_path / "a", spec)["te"][1]
    assert seg_list(mask) == ["100-500:1"]
    assert mask.perToolClass.iloc[0] == "rm2:LTR/Gypsy > LTR/Copia"
    assert mask.consensusClass.iloc[0] == "repeat:TE:ClassI:LTR"
    assert mask.agreement.iloc[0] == "order"
    (tmp_path / "b").mkdir()
    both = build_tables(tmp_path / "b", spec, segment_split="mask+class")["te"][1]
    assert seg_list(both) == ["100-300:1", "300-500:1"]


def test_lane_checks_pass_on_cartoon(cartoon):
    for lane_id, (seg_l, seg_bed, elem_bed, lane_tools) in cartoon.items():
        assert summary.check_lane(seg_l, seg_bed, elem_bed, lane_tools) == [], lane_id
        named = {x for s in seg_bed.supportingTools for x in s.split(",")}
        assert named <= set(lane_tools.ids)


def test_te_and_tandem_cover_the_combined_lane(cartoon):
    union = summary.covered_bp(pd.concat([cartoon["te"][1], cartoon["tandem"][1]]))
    assert union == summary.covered_bp(cartoon["combined"][1]) == 5700


def test_check_lane_reports_a_foreign_tool(cartoon):
    seg_l, seg_bed, elem_bed, lane_tools = cartoon["tandem"]
    bad = seg_bed.assign(supportingTools="rm2")
    assert any("outside the lane" in e
               for e in summary.check_lane(seg_l, bad, elem_bed, lane_tools))


def test_lanes_reject_unknown_tool(tmp_path):
    p = tmp_path / "lanes.tsv"
    p.write_text("lane_id\ttrack_suffix\tnoun\tshort_label\tlong_label\ttools\n"
                 "x\tX\t\tX\tX\trm2,nosuchtool\n")
    with pytest.raises(ValueError, match="nosuchtool"):
        vocab.load_lanes(str(p), vocab.ToolSet.load(os.path.join(CFG, "tools.tsv")))


# ---- regression: simulated scenarios through the whole build ---------------

@pytest.mark.skipif(not bigfiles.have_kent(os.path.join(REPO, "bin")),
                    reason="UCSC kent tools not installed in bin/")
def test_simulated_build_passes_lane_checks(tmp_path, monkeypatch):
    monkeypatch.chdir(REPO)
    sim = tmp_path / "sim"
    truth, beds = simulate.simulate_all(
        os.path.join(REPO, "tests", "data", "test.chrom.sizes"),
        outdir=str(sim), top_n=1, region_frac=0.25, density=0.30)
    for scenario in ("jitter", "unique", "classconflict", "tandem", "ltronly"):
        assert (truth.scenario == scenario).any(), scenario
    argv = ["build", "--assembly", "GCA_000000000.1",
            "--sizes", os.path.join(REPO, "tests", "data", "test.chrom.sizes"),
            "--out", str(tmp_path / "hub"), "--work", str(tmp_path / "work"),
            "--allow-missing"]
    for tool, path in beds.items():
        argv += ["--bed", f"{tool}={path}"]
    # build() exits non-zero if any lane check or hubCheck fails
    assert cli.main(argv) == 0
    asm = tmp_path / "hub" / "GCA_000000000.1"
    for name in ("repeatSegCombined", "repeatSegTE", "repeatSegTandem",
                 "repeatElemCombined", "repeatElemTE", "repeatElemTandem"):
        assert (asm / f"{name}.bb").exists(), name
    assert not (asm / "repeatSummary.bb").exists()
    trackdb = (asm / "trackDb.txt").read_text()
    assert "track repeatSegments" in trackdb and "track repeatElements" in trackdb
    assert "repeatSummary" not in trackdb
    # all six lane tracks are switched on in the hub and in the IGV session
    assert trackdb.count("parent repeatSegments on") == 3
    assert trackdb.count("parent repeatElements on") == 3
    # per-tool tracks: tool colour (no itemRgb), class-first hover, squish
    stanza = trackdb.split("track repeat_rm2\n")[1].split("\n\n")[0]
    assert "itemRgb" not in stanza and "visibility squish" in stanza
    assert "mouseOver $canonicalClass | $name" in stanza
    assert cli.main(["session", "--hub", str(asm),
                     "--out", str(tmp_path / "igv.xml")]) == 0
    xml = (tmp_path / "igv.xml").read_text()
    assert xml.count("repeatSeg") == 6 and xml.count('visible="false"') == 0


# ---- element conflict rules -------------------------------------------------

def test_class_conflict_does_not_spread_to_a_merged_neighbour(tmp_path):
    # The pattern at OX637609.1:14,998,063-14,998,395. Flank: rm2 says LTR
    # where pantera and edta say DNA (class conflict). Core: all three say
    # DNA/TIR and differ only on superfamily.
    t = build_tables(tmp_path, [
        ("rm2", 100, 400, "LTR/Gypsy"), ("rm2", 400, 700, "DNA/TcMar-Tc1"),
        ("pantera", 100, 700, "DNA/TcMar-Tc1"), ("edta", 100, 700, "DNA/DTC")])
    el = t["te"][2]
    palette = vocab.Palette.load(os.path.join(CFG, "palette.tsv"))
    assert list(zip(el.chromStart, el.chromEnd)) == [(100, 400), (400, 700)]
    flank, core = el.iloc[0], el.iloc[1]
    assert flank.conflict == "class" and flank.itemRgb == summary.CONFLICT_RGB
    assert core.conflict == "superfamily"
    assert core.itemRgb == palette.color_for("repeat:TE:ClassII:TIR")
    assert (core.thickStart, core.thickEnd) == (400, 700)
    # the segment track cuts at the same place, for the same reason
    seg = t["te"][1]
    assert seg_list(seg) == ["100-400:3", "400-700:3"]
    assert seg.itemRgb.iloc[0] == summary.CONFLICT_RGB
    assert seg.itemRgb.iloc[1] != summary.CONFLICT_RGB


def test_a_conflicted_sliver_does_not_colour_its_element(tmp_path):
    # 10 bp where rm2 switches to LTR inside a 600 bp DNA element both tools
    # otherwise agree on
    t = build_tables(tmp_path, [
        ("rm2", 100, 390, "DNA/TcMar-Tc1"), ("rm2", 390, 400, "LTR/Gypsy"),
        ("rm2", 400, 700, "DNA/TcMar-Tc1"), ("pantera", 100, 700, "DNA/TcMar-Tc1")])
    el = t["te"][2]
    assert list(zip(el.chromStart, el.chromEnd)) == [(100, 700)]
    assert el.conflict.iloc[0] == "none"
    assert el.itemRgb.iloc[0] != summary.CONFLICT_RGB
    # the segment track keeps the sliver as a feature and states the conflict
    # in its fields and hover, in the colour of the segment it is attached to
    seg = t["te"][1]
    assert seg_list(seg) == ["100-390:2", "390-400:2", "400-700:2"]
    assert seg.conflict.tolist() == ["none", "class", "none"]
    assert seg.itemRgb.iloc[1] == seg.itemRgb.iloc[0] != summary.CONFLICT_RGB
    assert ("disagree at class over 10 bp (coloured as the adjoining segment)"
            in hover(seg, 390, 400))
    assert summary.check_lane(*t["te"]) == []


def test_a_short_overlap_of_two_classes_is_not_black_in_either_design(tmp_path):
    # The pattern at OX637609.1:15,074,656-15,074,658: rm2's DNA call starts
    # 2 bp before edta's LINE call ends.
    t = build_tables(tmp_path, [
        ("rm2", 100, 330, "LINE/L1"), ("rm2", 330, 400, "DNA/TcMar-Tc1"),
        ("edta", 100, 332, "LINE/L1")])
    seg, el = t["te"][1], t["te"][2]
    assert seg_list(seg) == ["100-330:2", "330-332:2", "332-400:1"]
    assert seg.conflict.tolist() == ["none", "class", "none"]
    assert summary.CONFLICT_RGB not in seg.itemRgb.tolist()
    assert seg.itemRgb.iloc[1] == seg.itemRgb.iloc[0]
    assert list(zip(el.chromStart, el.chromEnd)) == [(100, 332), (332, 400)]
    assert summary.CONFLICT_RGB not in el.itemRgb.tolist()
    assert summary.check_lane(*t["te"]) == []


def test_a_short_conflict_with_no_segment_before_it_stays_black(tmp_path):
    # Nothing to attach the 10 bp to on its left: both designs keep it black.
    t = build_tables(tmp_path, [
        ("rm2", 100, 110, "LTR/Gypsy"), ("pantera", 100, 400, "DNA/TcMar-Tc1")])
    seg, el = t["te"][1], t["te"][2]
    assert seg_list(seg) == ["100-110:2", "110-400:1"]
    assert seg.itemRgb.iloc[0] == summary.CONFLICT_RGB
    assert "coloured as" not in hover(seg, 100, 110)
    assert list(zip(el.chromStart, el.chromEnd)) == [(100, 110), (110, 400)]
    assert el.itemRgb.iloc[0] == summary.CONFLICT_RGB


def test_element_support_never_exceeds_eligible(tmp_path):
    # A tandem finder overlaps 40 bp of a 600 bp DNA element two homology
    # tools agree on. Three tools meet at those bases; two are eligible over
    # the rest. Without the clamp in merge_for_display the element reads
    # nSupport 3, nEligible 2.
    t = build_tables(tmp_path, [
        ("rm2", 100, 700, "DNA/TcMar-Tc1"), ("pantera", 100, 700, "DNA/TcMar-Tc1"),
        ("fastan", 300, 340, "Satellite")])
    seg_l, seg_bed, el, lane_tools = t["combined"]
    assert list(zip(el.chromStart, el.chromEnd)) == [(100, 700)]
    assert (el.nSupport.iloc[0], el.nEligible.iloc[0]) == (3, 3)
    assert "detected by 3/3 eligible tools" in el.mouseOver.iloc[0]
    assert summary.check_lane(seg_l, seg_bed, el, lane_tools) == []
    assert any("nSupport > nEligible" in e for e in summary.check_lane(
        seg_l, seg_bed, el.assign(nEligible=2), lane_tools))


# ---- a restricted tool asserting a class outside its own scope --------------
#
# EDTA is declared structural_te, and its GFF3 also emits simple repeats.
# resolve_agreement drops that class vote; EDTA still counts toward support.

DNA = "DNA/TcMar-Tc1"


def one_element(tables, lane="te"):
    el = tables[lane][2]
    assert len(el) == 1
    return el.iloc[0]


def test_out_of_scope_class_does_not_dispute_a_te(tmp_path):
    t = build_tables(tmp_path, [("rm2", 100, 700, DNA), ("pantera", 100, 700, DNA),
                                ("edta", 300, 400, "Simple_repeat")])
    for lane, noun in (("te", "TE tools"), ("combined", "tools")):
        seg = t[lane][1]
        assert list(seg.conflict) == ["none"] * 3
        assert hover(seg, 300, 400).startswith(
            f"3 of 3 eligible {noun} · agree to superfamily; "
            "not counted, outside scope: edta | ")
        el = one_element(t, lane)
        assert (el.conflict, el.nSupport, el.nClassify) == ("none", 3, 2)
        assert "classified by rm2,pantera only" in el.mouseOver
        assert "edta=repeat:tandem:simple (outside scope)" in el.perToolClass
        assert summary.check_lane(*t[lane]) == []


def test_out_of_scope_class_alone_leaves_the_locus_unclassified(tmp_path):
    t = build_tables(tmp_path, [("edta", 300, 400, "Simple_repeat")])
    assert hover(t["te"][1], 300, 400) == (
        "1 of 1 eligible TE tools · unclassified; "
        "not counted, outside scope: edta | edta:tandem/simple")
    el = one_element(t)
    assert (el.consensusClass, el.nSupport, el.nClassify) == ("repeat", 1, 0)
    assert "unclassified by the detecting tool" in el.mouseOver


def test_out_of_scope_class_does_not_corroborate_a_tandem_finder(tmp_path):
    t = build_tables(tmp_path, [("edta", 300, 400, "Simple_repeat"),
                                ("trf", 300, 400, "Simple_repeat")])
    assert hover(t["combined"][1], 300, 400).startswith(
        "2 of 2 eligible tools · single classification (trf: tandem/simple); "
        "not counted, outside scope: edta | ")
    el = one_element(t, "combined")
    assert (el.consensusClass, el.nClassify) == ("repeat:tandem:simple", 1)
    assert "sole assertion at class" in el.mouseOver


def test_out_of_scope_class_does_not_anchor_over_an_in_scope_tool(tmp_path):
    # No homology tool calls here. Before the own-scope test, the two
    # restricted tools disputed TE against tandem.
    t = build_tables(tmp_path, [("edta", 300, 400, "Simple_repeat"),
                                ("fastltr", 300, 400, "LTR")])
    assert hover(t["te"][1], 300, 400).startswith(
        "2 of 2 eligible TE tools · single classification (fastltr: LTR); "
        "not counted, outside scope: edta | ")
    el = one_element(t)
    assert (el.consensusClass, el.conflict, el.nClassify) == (
        "repeat:TE:ClassI:LTR", "none", 1)


def test_homology_tool_tandem_call_still_disputes_a_te(tmp_path):
    # D2 is unchanged for unrestricted tools: Pantera may call any class.
    t = build_tables(tmp_path, [("rm2", 100, 700, DNA),
                                ("pantera", 300, 400, "Simple_repeat")])
    assert hover(t["te"][1], 300, 400).startswith(
        "2 of 2 eligible TE tools · disagree at TE vs tandem | ")
    assert list(t["te"][2].conflict) == ["none", "TE vs tandem", "none"]


def test_element_keeps_its_class_under_a_gated_tandem_finder(tmp_path):
    # fastan covers 100 bp of an LTR element that one TE tool calls. Its vote
    # is left out at a TE locus, and the element must not count it as a second
    # voter: it read "Repeat (unclassified) 2/2 ... agree to repeat".
    t = build_tables(tmp_path, [("rm2", 100, 700, "LTR/Gypsy"),
                                ("fastan", 300, 400, "Satellite")])
    el = one_element(t, "combined")
    assert (el.chromStart, el.chromEnd) == (100, 700)
    assert el.consensusClass == "repeat:TE:ClassI:LTR:Gypsy"
    assert (el.nSupport, el.nClassify) == (2, 1)
    assert "sole assertion at superfamily" in el.mouseOver
    assert "fastan=repeat:tandem (outside scope)" in el.perToolClass


def test_tracks_refuse_segments_without_class_mask(tmp_path):
    t = build_tables(tmp_path, [("rm2", 100, 700, DNA)])
    old = t["te"][0].drop(columns=["class_mask"])
    with pytest.raises(ValueError, match="class_mask"):
        summary.merge_for_display(old)
