"""Core, Complete and Partial summaries: the rule, the track plan, the two
layouts and the hub form. Fixtures are 100 bp units on one 10 kb sequence,
as in test_lanes.py."""
import hashlib
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from vgptrack import cli, hub, plan, vocab  # noqa: E402

CFG = os.path.join(REPO, "config")

# (tool, start, end, class[, divergence])
CARTOON = [
    ("rm2", 500, 4500, "LTR/Gypsy", 3.0),
    ("pantera", 1000, 4500, "LTR/Gypsy", 5.0),
    ("pantera", 6000, 7200, "DNA/hAT", 12.0),
    ("edta", 1000, 3800, "LTR/Gypsy", 4.0),
    ("ltrdenovo", 1000, 3000, "LTR"),
    ("fastan", 4200, 5000, "Satellite"),
]
CORE_ONLY = [h for h in CARTOON if h[0] != "ltrdenovo"]
PARTIAL = [h for h in CARTOON if h[0] != "edta"]
EXTENDED = CORE_ONLY + [("fastltr", 8000, 8600, "LTR/Gypsy", 4.0),
                        ("satellome", 9000, 9500, "Satellite")]


# both display styles on; the shipped config has the element style off
BOTH_STYLES = os.path.join(os.path.dirname(__file__), "data",
                           "display_styles_both.tsv")


def run_build(tmp_path, name, hits, layout="per-assembly", rm2="2.0.8",
              accession="GCA_000000001.1", hub_dir=None, extra=()):
    """Build a fixture. Returns (hub root, assembly dir, work dir)."""
    src = tmp_path / f"{name}_in"
    src.mkdir(exist_ok=True)
    sizes = src / "sizes"
    sizes.write_text("chrT\t10000\n")
    rows = {}
    for i, h in enumerate(hits):
        tool, start, end, cls = h[:4]
        div = str(h[4]) if len(h) > 4 else "NA"
        rows.setdefault(tool, []).append("\t".join(
            ["chrT", str(start), str(end), f"fam{i}", "500", "+", "NA", div]
            + ["NA"] * 3 + [cls] + ["NA"] * 3 + [f"{tool}_{i}"]))
    hub_root = hub_dir or (tmp_path / f"{name}_hub")
    work = tmp_path / f"{name}_work"
    argv = ["build", "--assembly", accession, "--sizes", str(sizes),
            "--out", str(hub_root), "--work", str(work), "--test-inputs",
            "--layout", layout, "--no-all-tool-segmentation", *extra]
    if "--styles" not in extra:
        argv += ["--styles", BOTH_STYLES]
    for tool, lines in rows.items():
        p = src / f"{tool}.bed"
        p.write_text("\n".join(lines) + "\n")
        argv += ["--bed", f"{tool}={p}"]
    if rm2 is not None and "rm2" in rows:
        argv += ["--tool-version", f"rm2={rm2}"]
    cwd = os.getcwd()
    os.chdir(REPO)
    try:
        assert cli.main(argv) == 0
    finally:
        os.chdir(cwd)
    return hub_root, hub_root / accession, work


def bed(work, track):
    path = work / f"{track}.bed"
    return [l.split("\t") for l in path.read_text().splitlines()] if path.exists() else None


def segs(work, track):
    return [f"{r[1]}-{r[2]}:{r[3]}" for r in bed(work, track)]


def hover(work, track, start, end):
    row = [r for r in bed(work, track) if (r[1], r[2]) == (str(start), str(end))]
    assert len(row) == 1
    return row[0][-1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def data_files(asm):
    return sorted(f for f in os.listdir(asm) if f.endswith((".bb", ".bw")))


# ---- the rule ---------------------------------------------------------------

def test_versions_compare_as_integers():
    ok = [v for v in ("2.0.7", "2.0.5", "2.0.4", "", "NA", "2.0.8rc", "2.0.8", "2.0.10")
          if plan.version_at_least(v, "2.0.8")]
    assert ok == ["2.0.8", "2.0.10"]


@pytest.mark.parametrize("version", ["2.0.7", "2.0.5", "", "NA", "two"])
def test_an_old_or_unreadable_rm2_is_refused(tmp_path, version):
    with pytest.raises(SystemExit) as e:
        run_build(tmp_path, "old", CARTOON, rm2=version)
    assert "rm2 version" in str(e.value)


def test_core_is_decided_by_presence_of_the_three_te_tools():
    tools = vocab.ToolSet.load(os.path.join(CFG, "tools.tsv"))
    lanes = vocab.load_lanes(os.path.join(CFG, "lanes.tsv"), tools)
    assert plan.decide_summaries(tools, lanes, {"rm2", "edta", "pantera"}) == ("core",)
    assert plan.decide_summaries(tools, lanes, {"rm2", "edta", "pantera", "ltrdenovo"}) \
        == ("core", "complete")
    assert plan.decide_summaries(tools, lanes, {"rm2", "edta", "fastan", "trf", "ltrdenovo"}) \
        == ("partial",)
    # WindowMasker is a core tool, so it never makes Complete differ from Core
    assert plan.decide_summaries(tools, lanes, {"rm2", "edta", "pantera", "windowmasker"}) \
        == ("core",)
    by_id = {l.lane_id: l for l in lanes}
    ran = {"rm2", "edta", "pantera", "windowmasker", "trf"}
    assert "windowmasker" in plan.core_tools(by_id["combined"], tools, ran)
    assert "windowmasker" not in plan.core_tools(by_id["te"], tools, ran)
    assert "windowmasker" not in plan.core_tools(by_id["tandem"], tools, ran)


# ---- Core + Complete, per-assembly layout -------------------------------------

@pytest.fixture
def cartoon(tmp_path):
    return run_build(tmp_path, "cartoon", CARTOON)


def test_core_lanes_count_core_tools_only(cartoon):
    _, asm, work = cartoon
    assert segs(work, "repeatSegCoreTE") == [
        "500-1000:1", "1000-3800:3", "3800-4500:2", "6000-7200:1"]
    assert hover(work, "repeatSegCoreTE", 1000, 3800).startswith(
        "3 of 3 eligible core TE tools · agree to superfamily")
    assert segs(work, "repeatSegCoreCombined") == [
        "500-1000:1", "1000-3800:3", "3800-4200:2", "4200-4500:3",
        "4500-5000:1", "6000-7200:1"]
    assert hover(work, "repeatSegCoreCombined", 4200, 4500).startswith(
        "3 of 4 eligible core tools · agree to superfamily; "
        "not counted, outside scope: fastan")
    assert segs(work, "repeatSegCoreTandem") == ["4200-5000:1"]
    assert hover(work, "repeatSegCoreTandem", 4200, 5000).startswith(
        "1 of 1 eligible core tandem tools · ")
    el = [(r[1], r[2], r[6], r[7]) for r in bed(work, "repeatElemCoreTE")]
    assert el[0] == ("500", "4500", "1000", "3800")
    assert el[1][:2] == ("6000", "7200")
    for track in ("repeatSegCoreTE", "repeatSegCoreCombined", "repeatElemCoreTE"):
        assert "ltrdenovo" not in (work / f"{track}.bed").read_text()


def test_complete_lanes_count_every_tool_run(cartoon):
    _, asm, work = cartoon
    assert segs(work, "repeatSegCompleteTE") == [
        "500-1000:1", "1000-3000:4", "3000-3800:3", "3800-4500:2", "6000-7200:1"]
    assert hover(work, "repeatSegCompleteTE", 1000, 3000).startswith(
        "4 of 4 eligible TE tools · ")


def test_a_complete_track_equal_to_core_is_not_built(cartoon):
    _, asm, work = cartoon
    files = data_files(asm)
    # tandem lane: fastan in both summaries; divergence: ltrdenovo reports none
    for absent in ("repeatSegCompleteTandem.bb", "repeatElemCompleteTandem.bb",
                   "repeatDivergenceHeatComplete.bb"):
        assert absent not in files
    for present in ("repeatSegCompleteTE.bb", "repeatElemCompleteCombined.bb",
                    "repeatSupportExt.bw", "repeatSupportFracComplete.bw",
                    "toolUniqueComplete.bb", "toolUniqueCore.bb",
                    "repeatDivergenceHeatCore.bb"):
        assert present in files
    trackdb = (asm / "trackDb.txt").read_text()
    assert "repeatSegCompleteTandem" not in trackdb
    assert "shortLabel VGP Repeats (core)" in trackdb
    assert "shortLabel VGP Repeats (complete)" in trackdb
    assert "superTrack" not in trackdb
    urls = [l.split()[1] for l in trackdb.splitlines() if l.strip().startswith("bigDataUrl")]
    assert sorted(urls) == files and len(set(urls)) == len(urls)
    doc = (asm / "documentation.html").read_text()
    assert "<code>repeatSegCompleteTandem</code>" in doc and "Same tools as Core" in doc
    assert "No extension tool reports consensus divergence" in doc
    for sec in hub.DOC_SECTIONS:
        assert f"<h2>{sec}</h2>" in doc


def test_single_tool_track_follows_its_summary(cartoon):
    _, asm, work = cartoon
    core = [(r[1], r[2], r[9]) for r in bed(work, "toolUniqueCore")]
    assert core == [("500", "1000", "rm2"), ("4500", "5000", "fastan"),
                    ("6000", "7200", "pantera")]


def test_core_tracks_are_listed_before_complete(cartoon):
    _, asm, _ = cartoon
    trackdb = (asm / "trackDb.txt").read_text()
    for core, other in (("repeatSegCoreTE", "repeatSegCompleteTE"),
                        ("repeatSupportCore", "repeatSupportExt"),
                        ("toolUniqueCore", "toolUniqueComplete")):
        assert trackdb.index(f"track {core}\n") < trackdb.index(f"track {other}\n")
    assert trackdb.index("track vgpRepeatsCore\n") < trackdb.index("track vgpRepeatsComplete\n")
    # Core: 3 + 3 lanes, divergence, single-tool. Complete: no tandem lanes
    # and no divergence track on this fixture.
    assert trackdb.count("parent vgpRepeatsCore on") == 8
    assert trackdb.count("parent vgpRepeatsComplete on") == 5
    top = [l.split()[1] for l in trackdb.splitlines() if l.startswith("track ")]
    assert top == ["vgpRepeatsCore", "vgpRepeatsComplete", "repeatSupport",
                   "repeatSupportFrac", "repeatByTool"]
    # per-tool tracks: tool colour (no itemRgb), class-first hover, squish
    stanza = trackdb.split("track repeat_rm2\n")[1].split("\n\n")[0]
    assert "itemRgb" not in stanza and "visibility squish" in stanza
    assert "mouseOver $canonicalClass | $name" in stanza
    assert "repeat_trf" not in trackdb


# ---- one summary --------------------------------------------------------------

def test_no_extension_tool_gives_one_summary(tmp_path):
    _, asm, work = run_build(tmp_path, "core", CORE_ONLY)
    assert not [f for f in os.listdir(asm) if "Complete" in f]
    trackdb = (asm / "trackDb.txt").read_text()
    assert "Complete" not in trackdb and "complete" not in trackdb
    top = [l.split()[1] for l in trackdb.splitlines() if l.startswith("track ")]
    assert top == ["vgpRepeatsCore", "repeatSupportCore",
                   "repeatSupportFracCore", "repeatByTool"]
    assert "a Complete summary would equal Core and is not built" in \
        (asm / "documentation.html").read_text().replace("\n", " ")
    assert segs(work, "repeatSegCoreTE") == [
        "500-1000:1", "1000-3800:3", "3800-4500:2", "6000-7200:1"]


def test_partial_never_names_core(tmp_path):
    _, asm, work = run_build(tmp_path, "partial", PARTIAL)
    names = os.listdir(asm)
    assert not [f for f in names if "Core" in f or "Complete" in f]
    assert "repeatSegPartialTE.bb" in names and "toolUniquePartial.bb" in names
    trackdb = (asm / "trackDb.txt").read_text()
    assert "Core" not in trackdb and "Complete" not in trackdb
    assert "shortLabel VGP Repeats (partial)" in trackdb
    assert "(core)" not in trackdb
    for r in bed(work, "repeatSegPartialTE") + bed(work, "repeatSegPartialCombined"):
        assert "core" not in r[-1]
    assert hover(work, "repeatSegPartialTE", 1000, 3000).startswith(
        "3 of 3 eligible TE tools · ")


# ---- Core does not change when an extension tool is added ----------------------

def test_core_outputs_are_identical_with_and_without_extension_tools(tmp_path):
    _, a, wa = run_build(tmp_path, "a", CORE_ONLY)
    _, b, wb = run_build(tmp_path, "b", EXTENDED)
    core = [f for f in data_files(a) if "Core" in f]
    assert len(core) == 10
    for f in core:
        assert sha(a / f) == sha(b / f), f
    for t in ("repeatSegCoreCombined", "repeatElemCoreTE", "toolUniqueCore"):
        assert (wa / f"{t}.bed").read_text() == (wb / f"{t}.bed").read_text()
    # satellome gives the tandem lane an extension tool, fastltr a divergence
    files = data_files(b)
    assert "repeatSegCompleteTandem.bb" in files
    assert "repeatDivergenceHeatComplete.bb" in files
    comp = [(r[1], r[2]) for r in bed(wb, "repeatDivergenceHeatComplete")]
    core_div = bed(wb, "repeatDivergenceHeatCore")
    assert ("8000", "8600") in comp
    assert all(int(r[2]) <= 8000 for r in core_div)


def test_windowmasker_counts_in_the_combined_lane_only(tmp_path):
    hits = CORE_ONLY + [("windowmasker", 300, 700, "Unknown"),
                        ("windowmasker", 2000, 2400, "Unknown"),
                        ("windowmasker", 9000, 9400, "Unknown")]
    _, asm, work = run_build(tmp_path, "wm", hits)
    for f in os.listdir(work):
        if f.endswith(".bed") and ("TE" in f or "Tandem" in f):
            assert "windowmasker" not in (work / f).read_text(), f
    comb = work / "repeatSegCoreCombined.bed"
    assert "windowmasker" in comb.read_text()
    # it adds to the count and to the eligible tools, and votes on no class
    assert hover(work, "repeatSegCoreCombined", 2000, 2400).startswith(
        "4 of 4 eligible core tools · agree to superfamily")
    assert hover(work, "repeatSegCoreTE", 1000, 3800).startswith(
        "3 of 3 eligible core TE tools · agree to superfamily")
    single = [(r[1], r[2], r[9]) for r in bed(work, "toolUniqueCore")]
    assert ("9000", "9400", "windowmasker") in single
    assert ("300", "500", "windowmasker") in single
    # rm2 and WindowMasker both call 500-700: no longer a single-tool call
    assert not [x for x in single if x[0] == "500"]


# ---- production inputs --------------------------------------------------------

def test_a_fixture_needs_test_inputs(tmp_path):
    p = tmp_path / "rm2.bed"
    p.write_text("chrT\t1\t2\n")
    with pytest.raises(SystemExit) as e:
        cli.main(["build", "--assembly", "GCA_000000001.1", "--sizes", str(p),
                  "--bed", f"rm2={p}", "--out", str(tmp_path / "h")])
    assert "--test-inputs" in str(e.value)


def test_a_run_table_outside_the_production_sources_is_refused(tmp_path, monkeypatch):
    monkeypatch.chdir(REPO)
    bedp = tmp_path / "rm2.bed"
    bedp.write_text("")
    runs = tmp_path / "runs.tsv"
    runs.write_text(
        "tool_id\tbed\tversion\trun_accession\tsource_url\tsource_checksum\tconverter\n"
        f"rm2\t{bedp}\t2.0.8\tGCA_000000001.1\tfile:///somewhere/rm2.out\tx\ty\n")
    with pytest.raises(SystemExit) as e:
        cli.main(["build", "--assembly", "GCA_000000001.1", "--sizes", str(bedp),
                  "--runs", str(runs), "--out", str(tmp_path / "h")])
    assert "source_url" in str(e.value) and "genomeark" in str(e.value)


def test_a_test_build_is_marked_and_kept_out_of_a_production_hub(tmp_path):
    root, asm, work = run_build(tmp_path, "t", CORE_ONLY)
    assert (asm / "documentation.html").read_text().startswith(plan.TEST_MARK)
    assert "\ttest\t" in (work / "track_plan.tsv").read_text()
    with pytest.raises(plan.InputRefused):
        hub.write_hub_files(str(root))


def test_the_assembly_must_be_an_accession(tmp_path):
    with pytest.raises(SystemExit) as e:
        run_build(tmp_path, "x", CORE_ONLY, accession="goby")
    assert "accession" in str(e.value)


# ---- the two layouts ----------------------------------------------------------

U2P = {"All": None, "BeyondCore": None}


def test_uniform_layout_has_one_trackdb_for_three_kinds_of_assembly(tmp_path):
    root = tmp_path / "hub"
    dirs = []
    for i, (name, hits) in enumerate((("cc", CARTOON), ("core", CORE_ONLY),
                                      ("part", PARTIAL))):
        # run_build exits non-zero if hubCheck or a directory check fails
        _, asm, _ = run_build(tmp_path, name, hits, layout="uniform",
                              accession=f"GCA_00000000{i + 1}.1", hub_dir=root)
        dirs.append(asm)
    assert len({(d / "trackDb.txt").read_text() for d in dirs}) == 1
    assert len({tuple(sorted(os.listdir(d))) for d in dirs}) == 1
    assert len(data_files(dirs[0])) == 20 + 10
    head = (root / "hub.txt").read_text()
    assert "genomesFile genomes.txt" in head and "useOneFile" not in head
    assert (root / "genomes.txt").read_text().count("genome GCA_") == 3
    assert "trackDb GCA_000000002.1/trackDb.txt" in (root / "genomes.txt").read_text()
    assert hub.check_hub(str(root), same_everywhere=True) == []
    trackdb = (dirs[0] / "trackDb.txt").read_text()
    assert "Complete" not in trackdb and "Partial" not in trackdb
    assert trackdb.count("hideEmptySubtracks on") == 3
    top = [l.split()[1] for l in trackdb.splitlines() if l.startswith("track ")]
    assert top == ["vgpRepeatsCore", "vgpRepeatsAll", "repeatSupport",
                   "repeatSupportFrac", "repeatByTool"]


@pytest.mark.parametrize("hits,other", [(CARTOON, "Complete"), (PARTIAL, "Partial"),
                                         (CORE_ONLY, None)])
def test_both_layouts_hold_the_same_data(tmp_path, hits, other):
    _, pa, pw = run_build(tmp_path, "p", hits, layout="per-assembly")
    _, ua, uw = run_build(tmp_path, "u", hits, layout="uniform")
    suffix = {"Complete": " | Complete summary",
              "Partial": " | Partial summary: edta not run", None: ""}[other]
    compared = 0
    for f in data_files(pa):
        t = f.rsplit(".", 1)[0]
        u = t
        if other:
            u = (t.replace("SupportExt", "SupportBeyondCore")
                  .replace("SupportPartial", "SupportBeyondCore")
                  .replace(other, "All"))
        ext = "bed" if f.endswith(".bb") else "bedGraph"
        got = (uw / f"{u}.{ext}").read_text()
        if u.startswith("repeatSegAll"):
            assert suffix in got
            got = got.replace(suffix, "")
        assert got == (pw / f"{t}.{ext}").read_text(), f
        compared += 1
    assert compared == len(data_files(pa))
    # every other file of the uniform directory is an empty placeholder
    filled = {l.split("\t")[9] for l in (uw / "track_plan.tsv").read_text().splitlines()
              if l.split("\t")[10] == "built"}
    assert len(filled) == compared


def test_a_tool_without_a_shared_stanza_stops_a_uniform_build(tmp_path):
    tools = tmp_path / "tools.tsv"
    tools.write_text("\n".join(
        l[::-1].replace("\tyes\t"[::-1], "\tno\t"[::-1], 1)[::-1]
        if l.startswith("satellome\t") else l
        for l in open(os.path.join(CFG, "tools.tsv")).read().split("\n")))
    with pytest.raises(SystemExit) as e:
        run_build(tmp_path, "s", EXTENDED, layout="uniform",
                  extra=("--tools", str(tools)))
    assert "hub_track" in str(e.value)


# ---- display styles -----------------------------------------------------------

@pytest.mark.parametrize("off,gone,kept", [("elem", "repeatElem", "repeatSeg"),
                                            ("seg", "repeatSeg", "repeatElem")])
def test_a_display_style_can_be_switched_off(tmp_path, off, gone, kept):
    styles = tmp_path / "styles.tsv"
    lines = open(BOTH_STYLES).read().splitlines()
    styles.write_text("\n".join(
        l.replace("\tyes\t", "\tno\t") if l.startswith(off + "\t") else l
        for l in lines) + "\n")
    _, asm, _ = run_build(tmp_path, "st", CARTOON, extra=("--styles", str(styles)))
    names = os.listdir(asm)
    assert not [f for f in names if f.startswith(gone)]
    assert [f for f in names if f.startswith(kept)]
    assert gone not in (asm / "trackDb.txt").read_text()


def test_shipped_config_builds_segments_only(tmp_path):
    shipped = os.path.join(CFG, "display_styles.tsv")
    _, asm, _ = run_build(tmp_path, "sh", CARTOON, extra=("--styles", shipped))
    names = os.listdir(asm)
    assert [f for f in names if f.startswith("repeatSeg")]
    assert not [f for f in names if f.startswith("repeatElem")]
    assert "repeatElem" not in (asm / "trackDb.txt").read_text()


# ---- build stamp --------------------------------------------------------------

def test_build_stamp_is_in_the_directory_the_page_and_the_trackdb(tmp_path):
    import json
    from vgptrack import buildinfo
    _, asm, _ = run_build(tmp_path, "bs", EXTENDED)
    stamp = json.loads((asm / "build_info.json").read_text())
    code = buildinfo.code_version()
    assert stamp["commit"] == code["commit"]
    assert stamp["uncommitted_changes"] == bool(code["uncommitted"])
    assert stamp["build_kind"] == "test" and stamp["layout"] == "per-assembly"
    assert set(stamp["inputs"]) == {h[0] for h in EXTENDED}
    line = buildinfo.one_line(stamp)
    assert stamp["commit"][:10] in line
    assert "<h3>Build</h3>" in (asm / "documentation.html").read_text()
    assert line in (asm / "documentation.html").read_text()
    assert "# Build: " + line in (asm / "trackDb.txt").read_text()


def test_uniform_trackdb_has_no_build_stamp(tmp_path):
    _, asm, _ = run_build(tmp_path, "bu", EXTENDED, layout="uniform")
    assert "# Build:" not in (asm / "trackDb.txt").read_text()
    assert (asm / "build_info.json").exists()
    assert "<h3>Build</h3>" in (asm / "documentation.html").read_text()


def test_production_build_needs_a_commit_and_a_clean_tree():
    from vgptrack import buildinfo
    clean = {"commit": "a" * 40, "tag": "", "uncommitted": [], "source": "git"}
    assert buildinfo.refuse_reason(clean) == ""
    assert "vgptrack/plan.py" in buildinfo.refuse_reason(
        dict(clean, uncommitted=["vgptrack/plan.py"]))
    assert buildinfo.ENV_COMMIT in buildinfo.refuse_reason(dict(clean, commit=""))


def test_code_version_outside_git_reads_the_environment(tmp_path, monkeypatch):
    from vgptrack import buildinfo
    monkeypatch.delenv(buildinfo.ENV_COMMIT, raising=False)
    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path.parent))
    assert buildinfo.code_version(str(tmp_path))["commit"] == ""
    monkeypatch.setenv(buildinfo.ENV_COMMIT, "b" * 40)
    got = buildinfo.code_version(str(tmp_path))
    assert got["commit"] == "b" * 40 and got["source"] == buildinfo.ENV_COMMIT


def test_page_describes_only_the_enabled_styles(tmp_path):
    shipped = os.path.join(CFG, "display_styles.tsv")
    _, asm, _ = run_build(tmp_path, "ps", CARTOON, extra=("--styles", shipped))
    page = (asm / "documentation.html").read_text()
    assert "Repeat support segments" in page
    assert "Repeat elements (merged)" not in page and "two ways" not in page
    _, both, _ = run_build(tmp_path, "pb", CARTOON)
    assert "Repeat elements (merged)" in (both / "documentation.html").read_text()
