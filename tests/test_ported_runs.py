"""Ported RepeatModeler2 runs and superseded assembly versions, in the
deposition tracker and in the input fetcher. The last tests cover the runs
made on the GenBank/RefSeq partner of an assembly and the names of its alias
table.

Nothing here uses the network. The tracker build runs on a bucket listing of
four made-up species and on NCBI records written into a temporary cache. The
accessions of the two ported assemblies are those of tests/data/ported_runs.tsv;
their sequence records are invented.
"""
import csv
import importlib.util
import json
import os
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST = os.path.join(REPO, "tests", "data", "ported_runs.tsv")
sys.path.insert(0, REPO)
RM2 = "downstream_analyses/repeats/systematic_annotations/RepeatModeler-v2.0.8/"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(REPO, path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


bt = load("build_tracker", "tracker/build_tracker.py")
fetch = load("fetch_production_inputs", "scripts/fetch_production_inputs.py")

# assembly ID: (freeze-table accession, publication accession)
SPECIES = {
    "bAcaChl1": ("GCA_016904835.2", "GCA_016904835.3"),   # ported, same records
    "mSacBil1": ("GCA_036850765.1", "GCA_036850765.2"),   # ported, new organelle record
    "fAaaBbb1": ("GCA_000000003.1", "GCA_000000003.2"),   # run on .1 was superseded
    "fCccDdd1": ("GCA_000000004.1", "GCA_000000004.1"),   # run on the accession, not ported
}
CHROM = ["assembled-molecule", "Chromosome"]
MITO = ["assembled-molecule", "Mitochondrion", "MT"]
SEQS = {
    "GCA_016904835.2": [["CM1.1", None, 1000] + CHROM + ["1"], ["CM2.1", None, 500] + CHROM + ["2"]],
    "GCA_016904835.3": [["CM1.1", None, 1000] + CHROM + ["1"], ["CM2.1", None, 500] + CHROM + ["2"]],
    "GCA_036850765.1": [["CM3.1", None, 1000] + CHROM + ["1"], ["CM4.1", None, 16] + MITO],
    "GCA_036850765.2": [["CM3.1", None, 1000] + CHROM + ["1"], ["CM4.2", None, 17] + MITO],
    "GCA_000000003.1": [["CM5.1", None, 1000] + CHROM + ["1"]],
    "GCA_000000003.2": [["CM5.2", None, 1100] + CHROM + ["1"]],
    "GCA_000000004.1": [["CM6.1", None, 1000] + CHROM + ["1"]],
}
# the files in the bucket, by the accession in their names
DEPOSITED = ["GCA_016904835.3", "GCA_036850765.2", "GCA_000000004.1"]
SUPERSEDED = "GCA_000000003.1"


def bucket():
    keys = []
    for acc in DEPOSITED:
        keys += [RM2 + f"RepeatMasker/{acc}.fa.out", RM2 + f"fasta/{acc}-families.fa",
                 RM2 + f"stk/{acc}-families.stk"]
    keys += [RM2 + f"superseded_assembly_versions/RepeatMasker/{SUPERSEDED}.fa.out",
             RM2 + f"superseded_assembly_versions/fasta/{SUPERSEDED}-families.fa",
             RM2 + f"superseded_assembly_versions/stk/{SUPERSEDED}-families.stk"]
    return [{"key": k, "size": 10, "mtime": "2026-12-08T00:00:00.000Z", "etag": "e%d" % n}
            for n, k in enumerate(keys)]


def build(tmp_path, monkeypatch, manifest):
    """Run the tracker build offline. -> rows of deposition_status.tsv, log lines."""
    cache, out = tmp_path / "cache", tmp_path / "out"
    for kind in ("report", "revisions", "seqs"):
        (cache / kind).mkdir(parents=True)
    for acc, seqs in SEQS.items():
        root = acc.split(".")[0]
        chain = sorted(a for a in SEQS if a.startswith(root))
        (cache / "report" / f"{acc}.json").write_text(json.dumps({
            "accession": acc, "found": True, "paired": None, "asm_name": acc, "status": "current",
            "level": "Chromosome", "release": "2026-01-0" + acc[-1], "taxid": root[-1],
            "organism": "Species " + root[-1], "length": sum(s[2] for s in seqs)}))
        (cache / "revisions" / f"{acc}.json").write_text(json.dumps(
            [{"gca": a, "gcf": None, "name": a, "release": "2026-01-0" + a[-1]} for a in chain]))
        (cache / "seqs" / f"{acc}.json").write_text(json.dumps(seqs))
    (tmp_path / "publication.tsv").write_text(
        "# exported: 2026-12-08\nassembly_id\taccession\n"
        + "".join(f"{sid}\t{pub}\n" for sid, (_, pub) in SPECIES.items()))
    refs = tmp_path / "references.tsv"
    refs.write_text(
        "id\tlabel\tshort\tkind\trole\tfile\tcolumn\ttwin_column\tadds_rows\tsource\n"
        "publication\tPublication table\tpublication\ttable\treference\tpublication.tsv\taccession\t\tyes\ttest\n"
        "freeze_table\tFreeze table\tfreeze\tfreeze\treference\t\t\t\t\ttest\n"
        "most_used\tMost used\tmost used\tmost_used\treference\t\t\t\t\ttest\n")

    def no_network(url, *a, **k):
        raise AssertionError("the test build asked for " + url)

    monkeypatch.setattr(bt, "http_get", no_network)
    monkeypatch.setattr(bt, "s3_list", lambda prefix: bucket())
    monkeypatch.setattr(bt, "read_freeze", lambda: [
        {"id": sid, "lineage": "Fishes", "superorder": "", "sci": "Species " + fz.split(".")[0][-1],
         "name": sid, "taxid": fz.split(".")[0][-1], "acc": fz} for sid, (fz, _) in SPECIES.items()])
    logs = []
    data = bt.build(str(out), str(cache), os.path.join(REPO, "tracker", "tracker_products.tsv"),
                    content_check=False, log=logs.append, references_path=str(refs),
                    ported_source=manifest)
    bt.write_tables(data, str(out))
    bt.write_rerun_lists(data, str(out))
    bt.write_page(data, os.path.join(REPO, "tracker", "tracker_template.html"), str(out / "index.html"))
    with open(out / "deposition_status.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t")), logs


def rows_of(rows, reference, assembly, product):
    return [r for r in rows if (r["reference"], r["assembly_id"], r["product"]) == (reference, assembly, product)]


def test_the_manifest_is_read_with_comments_and_unknown_columns():
    for mod in (bt, fetch):
        ported = mod.load_ported(MANIFEST) if mod is fetch else mod.load_ported(MANIFEST, log=lambda m: None)
        assert sorted(ported) == ["GCA_016904835.3", "GCA_036850765.2"]
        assert ported["GCA_016904835.3"]["run_accession"] == "GCA_016904835.2"
        assert ported["GCA_036850765.2"]["basis"] == "organelle_only"


def test_a_missing_manifest_means_no_ported_run(tmp_path, monkeypatch):
    logs = []
    assert bt.load_ported(str(tmp_path / "absent.tsv"), log=logs.append) == {}
    assert "no run is treated as ported" in logs[0]
    assert fetch.load_ported(str(tmp_path / "absent.tsv")) == {}

    def http_404(url, *a, **k):
        raise bt.urllib.error.HTTPError(url, 404, "Not Found", None, None)

    monkeypatch.setattr(bt, "http_get", http_404)
    assert bt.load_ported(bt.PORTED_URL, log=logs.append) == {}
    assert "HTTP 404" in logs[1]


def test_a_manifest_row_needs_two_different_accessions(tmp_path):
    p = tmp_path / "m.tsv"
    p.write_text("assembly_id\taccession\trun_accession\tbasis\n"
                 "a\tGCA_000000001.2\tGCA_000000001.2\tidentical_nuclear_records\n"
                 "b\tGCA_000000002\tGCA_000000002.1\tidentical_nuclear_records\n"
                 "c\tGCA_000000003.2\tGCA_000000003.1\tidentical_nuclear_records\n")
    assert list(bt.load_ported(str(p), log=lambda m: None)) == ["GCA_000000003.2"]
    assert list(fetch.load_ported(str(p))) == ["GCA_000000003.2"]


def test_a_ported_run_is_reported_on_the_accession_it_ran_on(tmp_path, monkeypatch):
    rows, logs = build(tmp_path, monkeypatch, MANIFEST)
    for sid, basis in (("bAcaChl1", "identical_nuclear_records"), ("mSacBil1", "organelle_only")):
        freeze_acc, pub_acc = SPECIES[sid]
        for reference in ("publication", "freeze_table", "most_used"):
            for product in ("rm2_out", "rm2_lib"):
                (r,) = rows_of(rows, reference, sid, product)
                assert r["run_on"] == freeze_acc            # the manifest, not the file name
                assert pub_acc in r["url"]
                assert r["relation"] == "ported"
                assert r["status"] == "equivalent"          # never direct, also when the reference is the run accession
                assert r["usable_in_summary_track"] == "yes"
                assert "ported_runs.tsv" in r["note"] and basis in r["note"]
    (r,) = rows_of(rows, "publication", "mSacBil1", "rm2_out")
    assert r["assembly_difference"] == "organelle_only"
    # a run made on the reference accession is no version mismatch, ported or not
    with open(tmp_path / "out" / "version_mismatches.tsv") as fh:
        mism = {(m["reference"], m["assembly_id"]): m for m in csv.DictReader(fh, delimiter="\t")}
    assert sorted(mism) == [("publication", "bAcaChl1"), ("publication", "mSacBil1")]
    assert mism[("publication", "bAcaChl1")]["run_on"] == "GCA_016904835.2"
    (r,) = rows_of(rows, "publication", "fCccDdd1", "rm2_out")   # not in the manifest: unchanged
    assert (r["run_on"], r["relation"], r["status"]) == ("GCA_000000004.1", "exact", "direct")
    assert any("2 of 2 manifest accession(s)" in m for m in logs)
    assert not any("WARNING" in m for m in logs)


def test_without_a_manifest_the_file_name_gives_the_run_accession(tmp_path, monkeypatch):
    rows, logs = build(tmp_path, monkeypatch, str(tmp_path / "absent.tsv"))
    assert not [r for r in rows if r["relation"] == "ported"]
    (r,) = rows_of(rows, "publication", "bAcaChl1", "rm2_out")
    assert (r["run_on"], r["relation"], r["status"]) == ("GCA_016904835.3", "exact", "direct")
    (r,) = rows_of(rows, "freeze_table", "bAcaChl1", "rm2_out")
    assert (r["run_on"], r["relation"], r["status"]) == ("GCA_016904835.3", "other_version", "equivalent")
    assert any("no run is treated as ported" in m for m in logs)


def test_a_manifest_that_ncbi_contradicts_is_flagged(tmp_path, monkeypatch):
    m = tmp_path / "m.tsv"
    m.write_text("assembly_id\taccession\trun_accession\tbasis\n"
                 "fCccDdd1\tGCA_000000004.1\tGCA_000000003.1\tidentical_nuclear_records\n")
    rows, logs = build(tmp_path, monkeypatch, str(m))
    (r,) = rows_of(rows, "publication", "fCccDdd1", "rm2_out")
    assert (r["run_on"], r["relation"], r["status"]) == ("GCA_000000003.1", "ported", "not_comparable")
    assert r["usable_in_summary_track"] == "no" and "different nuclear sequences" in r["note"]
    assert any("WARNING" in x for x in logs)


def test_superseded_files_are_not_deposits(tmp_path, monkeypatch):
    rows, logs = build(tmp_path, monkeypatch, MANIFEST)
    for reference in ("publication", "freeze_table", "most_used"):
        for product in ("rm2_out", "rm2_lib"):
            (r,) = rows_of(rows, reference, "fAaaBbb1", product)
            assert r["status"] in ("absent", "no_reference") and r["url"] == ""
    assert not [r for r in rows if "superseded_assembly_versions" in r["url"]]
    assert any("3 object(s) under superseded_assembly_versions/" in m for m in logs)


def test_a_pattern_that_matches_a_superseded_key_still_finds_no_deposit():
    loose = [{"product_id": "x", "id_type": "acc",
              "re": bt.re.compile(r"^.*/(?P<acc>GC[AF]_\d{9}\.\d+)\.fa\.out$")}]
    dep = bt.classify_keys(bucket(), loose)
    assert sorted(rid for _, rid in dep) == sorted(DEPOSITED)


def run_fetch(tmp_path, monkeypatch, assembly, bed_names, manifest, extra=(), found_under=None):
    sizes = tmp_path / "chrom.sizes"
    sizes.write_text("CM1.1\t1000\nCM2.1\t500\nJA3.1\t100\n")
    under = found_under or assembly
    url = fetch.GENOMEARK + RM2 + f"RepeatMasker/{under}.fa.out"

    def convert(kind, raw, bed, args, work):
        with open(bed, "w") as fh:
            fh.writelines(f"{n}\t0\t10\n" for n in bed_names)
        return "scripts/rmout2bed.py"

    monkeypatch.setattr(fetch, "locate", lambda prod, acc, tolid: url if acc == under else None)
    monkeypatch.setattr(fetch, "paired_accession", lambda acc: None)   # no NCBI lookup in a test
    monkeypatch.setattr(fetch, "download", lambda u, dest: "md5")
    monkeypatch.setattr(fetch, "convert", convert)
    if "--partner-organelles" not in extra:                            # no NCBI lookup either
        monkeypatch.setattr(fetch, "organelle_names", lambda acc, source=None: set())
    out = tmp_path / "prod"
    monkeypatch.setattr(sys, "argv", ["fetch", "--assembly", assembly, "--sizes", str(sizes), "--out", str(out),
                                      "--only", "rm2", "--ported-runs", manifest, *extra])
    fetch.main()
    with open(out / "runs.tsv") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def test_the_run_table_of_a_ported_assembly_names_the_true_run(tmp_path, monkeypatch):
    (r,) = run_fetch(tmp_path, monkeypatch, "GCA_016904835.3", ["CM1.1", "CM2.1"], MANIFEST)
    assert r["run_accession"] == "GCA_016904835.2"
    assert "GCA_016904835.3.fa.out" in r["source_url"]
    # the build accepts another run accession only with a same_sequences statement
    assert "ported_runs.tsv" in r["same_sequences"] and "sequences of GCA_016904835.3" in r["same_sequences"]


def test_a_ported_run_with_foreign_sequences_is_left_out(tmp_path, monkeypatch):
    assert run_fetch(tmp_path, monkeypatch, "GCA_016904835.3", ["CM1.1", "CM9.1"], MANIFEST) == []


def test_the_run_table_is_unchanged_without_a_manifest(tmp_path, monkeypatch):
    for manifest in (str(tmp_path / "absent.tsv"), MANIFEST):
        acc = "GCA_016904835.3" if "absent" in manifest else "GCA_000000004.1"
        (r,) = run_fetch(tmp_path, monkeypatch, acc, ["CM1.1"], manifest)
        assert (r["run_accession"], r["same_sequences"]) == (acc, "")


# ---- names of the GenBank/RefSeq partner -------------------------------------

HUB_ALIAS = os.path.join(REPO, "tests", "data", "hub_GCA.chromAlias.txt")          # no refseq column
PARTNER_ALIAS = os.path.join(REPO, "tests", "data", "partner_GCF.chromAlias.txt")  # refseq and genbank


def test_the_partner_table_adds_only_names_paired_with_a_sequence_of_the_hub(tmp_path):
    sizes = tmp_path / "chrom.sizes"
    sizes.write_text("CM1.1\t1000\nCM2.1\t500\nJA3.1\t100\n")
    names = fetch.primary_names(str(sizes), HUB_ALIAS)
    assert "NC_1.1" not in names and names["chr1"] == "CM1.1"
    with open(PARTNER_ALIAS) as fh:
        added = fetch.partner_names(fh.read(), names)
    # NW_9.1 pairs with JA9.1, which the hub does not have; NC_7.1 has no GenBank name.
    # chrUn_NW_3v1 is in a column that is not read.
    assert added == {"NC_1.1": "CM1.1", "NC_2.1": "CM2.1", "NW_3.1": "JA3.1"}
    with open(HUB_ALIAS) as fh:                      # a table without both columns adds nothing
        assert fetch.partner_names(fh.read(), names) == {}


def test_a_run_on_the_partner_is_fetched_and_its_names_resolve(tmp_path, monkeypatch):
    from vgptrack import ingest
    (r,) = run_fetch(tmp_path, monkeypatch, "GCA_000000005.1", ["NC_1.1", "NW_3.1", "CM2.1"],
                     str(tmp_path / "absent.tsv"), found_under="GCF_000000005.1",
                     extra=["--alias", HUB_ALIAS, "--partner", "GCF_000000005.1", "--partner-alias", PARTNER_ALIAS])
    assert r["run_accession"] == "GCF_000000005.1"            # the accession of the run, not the hub's
    assert "GCF_000000005.1.fa.out" in r["source_url"]
    assert "all 3 sequence names of the BED are sequences of GCA_000000005.1" in r["same_sequences"]
    assert "2 of them are named as in GCF_000000005.1" in r["same_sequences"]
    merged = tmp_path / "prod" / "chromAlias.txt"
    alias = ingest.load_chrom_alias(str(merged))                # what `vgptrack build --alias` reads
    assert (alias["NC_1.1"], alias["NW_3.1"], alias["chr2"]) == ("CM1.1", "JA3.1", "CM2.1")
    assert "NC_2.1" not in alias and "NW_9.1" not in alias      # only the names a BED needed
    with open(HUB_ALIAS) as fh:
        assert merged.read_text().startswith(fh.read())


def test_alias_in_the_output_directory_keeps_its_lines(tmp_path, monkeypatch):
    from vgptrack import ingest
    out = tmp_path / "prod"
    out.mkdir()
    own = out / "chromAlias.txt"                     # --alias is the file the script writes
    with open(HUB_ALIAS) as fh:
        hub = fh.read()
    own.write_text(hub)
    extra = ["--alias", str(own), "--partner", "GCF_000000005.1", "--partner-alias", PARTNER_ALIAS]
    run_fetch(tmp_path, monkeypatch, "GCA_000000005.1", ["NC_1.1", "NW_3.1", "CM2.1"],
              str(tmp_path / "absent.tsv"), found_under="GCF_000000005.1", extra=extra)
    first = own.read_text()
    assert first.startswith(hub)                     # the assembly's own lines are still there
    alias = ingest.load_chrom_alias(str(own))
    assert (alias["NC_1.1"], alias["NW_3.1"], alias["chr2"]) == ("CM1.1", "JA3.1", "CM2.1")
    assert not (out / "chromAlias.txt.tmp").exists()


def test_strip_added_names_removes_only_the_appended_block():
    hub = "CM1.1\tchr1\n# a comment of the hub\nCM2.1\tchr2\n"
    added = f"# 2 name(s) {fetch.ADDED_MARK} from the alias table of X (y): a, b\nCM1.1\tNC_1.1\n"
    assert fetch.strip_added_names(hub + added) == hub
    assert fetch.strip_added_names(hub) == hub
    assert fetch.strip_added_names("") == ""


def test_a_partner_name_that_the_hub_lacks_leaves_the_run_out(tmp_path, monkeypatch):
    rows = run_fetch(tmp_path, monkeypatch, "GCA_000000005.1", ["NC_1.1", "NW_9.1"],
                     str(tmp_path / "absent.tsv"), found_under="GCF_000000005.1",
                     extra=["--alias", HUB_ALIAS, "--partner", "GCF_000000005.1", "--partner-alias", PARTNER_ALIAS])
    assert rows == []


def test_rows_on_an_organelle_of_the_partner_are_dropped(tmp_path, monkeypatch):
    org = tmp_path / "organelles.txt"
    org.write_text("# organelles of the partner\nNC_7.1\n")
    (r,) = run_fetch(tmp_path, monkeypatch, "GCA_000000005.1", ["NC_1.1", "NC_7.1", "CM2.1", "NC_7.1"],
                     str(tmp_path / "absent.tsv"), found_under="GCF_000000005.1",
                     extra=["--alias", HUB_ALIAS, "--partner", "GCF_000000005.1", "--partner-alias", PARTNER_ALIAS,
                            "--partner-organelles", str(org)])
    assert r["run_accession"] == "GCF_000000005.1"
    assert "all 2 sequence names of the BED are sequences of GCA_000000005.1" in r["same_sequences"]
    assert "dropped 2 rows on 1 organelle sequence(s) of GCF_000000005.1" in r["same_sequences"]
    with open(tmp_path / "prod" / "beds" / "GCA_000000005.1.rm2.bed") as fh:
        assert [l.split("\t")[0] for l in fh] == ["NC_1.1", "CM2.1"]
    assert (tmp_path / "prod" / "rm2.dropped_sequences.tsv").read_text() == "sequence\trows\nNC_7.1\t2\n"


def test_an_unknown_name_beside_an_organelle_still_leaves_the_run_out(tmp_path, monkeypatch):
    org = tmp_path / "organelles.txt"
    org.write_text("NC_7.1\n")
    rows = run_fetch(tmp_path, monkeypatch, "GCA_000000005.1", ["NC_1.1", "NC_7.1", "NW_9.1"],
                     str(tmp_path / "absent.tsv"), found_under="GCF_000000005.1",
                     extra=["--alias", HUB_ALIAS, "--partner", "GCF_000000005.1", "--partner-alias", PARTNER_ALIAS,
                            "--partner-organelles", str(org)])
    assert rows == []


def test_no_merged_alias_file_when_the_hub_table_resolves_every_name(tmp_path, monkeypatch):
    (r,) = run_fetch(tmp_path, monkeypatch, "GCA_000000005.1", ["CM1.1", "chr2"], str(tmp_path / "absent.tsv"),
                     extra=["--alias", HUB_ALIAS, "--partner", "GCF_000000005.1", "--partner-alias", PARTNER_ALIAS])
    assert (r["run_accession"], r["same_sequences"]) == ("GCA_000000005.1", "")
    assert not (tmp_path / "prod" / "chromAlias.txt").exists()
