"""The NGSEP file in the input fetcher: rows on sequences that are not in the
assembly are dropped, and the file is used only when every chromosome of the
assembly has a row.

Nothing here uses the network. The chromosomes come from a local file
(--chromosomes), and the download and the conversion are replaced.
"""
import csv
import importlib.util
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
HUB_ALIAS = os.path.join(REPO, "tests", "data", "hub_GCA.chromAlias.txt")          # no refseq column
PARTNER_ALIAS = os.path.join(REPO, "tests", "data", "partner_GCF.chromAlias.txt")  # refseq and genbank
ACC = "GCA_000000005.1"

spec = importlib.util.spec_from_file_location(
    "fetch_production_inputs", os.path.join(REPO, "scripts", "fetch_production_inputs.py"))
fetch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fetch)


def run_fetch(tmp_path, monkeypatch, bed_names, chromosomes=("CM1.1", "CM2.1"), extra=()):
    """Fetch NGSEP for an assembly of two chromosomes (CM1.1, CM2.1) and one
    scaffold (JA3.1). *bed_names* gives the sequence name of each BED row.
    -> rows of runs.tsv, output directory, log lines"""
    sizes = tmp_path / "chrom.sizes"
    sizes.write_text("CM1.1\t1000\nCM2.1\t500\nJA3.1\t100\n")
    url = fetch.GENOMEARK + fetch.REPEATS + "systematic_annotations/NGSEPLTRSv511/fAaaBbb1_NGSEPLTRS.gff"

    def convert(kind, raw, bed, args, work):
        with open(bed, "w") as fh:
            fh.writelines(f"{n}\t{10 * i}\t{10 * i + 5}\n" for i, n in enumerate(bed_names))
        return "scripts/ltrdenovogff2bed.py"

    def no_network(*a, **k):
        raise AssertionError("the test asked for the network")

    logs = []
    monkeypatch.setattr(fetch, "http", no_network)
    monkeypatch.setattr(fetch, "log", logs.append)
    monkeypatch.setattr(fetch, "locate", lambda prod, acc, tolid: url)
    monkeypatch.setattr(fetch, "paired_accession", lambda acc: None)
    monkeypatch.setattr(fetch, "download", lambda u, dest: "md5")
    monkeypatch.setattr(fetch, "convert", convert)
    out = tmp_path / "prod"
    argv = ["fetch", "--assembly", ACC, "--tolid", "fAaaBbb1", "--sizes", str(sizes),
            "--out", str(out), "--only", "ltrdenovo", *extra]
    if chromosomes is not None:
        chrom = tmp_path / "chromosomes.txt"
        chrom.write_text("# chromosomes of the test assembly\n" + "".join(c + "\n" for c in chromosomes))
        argv += ["--chromosomes", str(chrom)]
    monkeypatch.setattr(sys, "argv", argv)
    fetch.main()
    with open(out / "runs.tsv") as fh:
        rows = list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))
    return rows, out, logs


def bed_rows(out):
    with open(out / "beds" / f"{ACC}.ltrdenovo.bed") as fh:
        return [l.split("\t")[0] for l in fh]


def dropped(out):
    with open(out / "ltrdenovo.dropped_sequences.tsv") as fh:
        return {r["sequence"]: int(r["rows"]) for r in csv.DictReader(fh, delimiter="\t")}


def test_a_mixed_file_with_every_chromosome_is_filtered(tmp_path, monkeypatch):
    rows, out, logs = run_fetch(tmp_path, monkeypatch,
                                ["CM1.1", "XX1.1", "CM2.1", "XX1.1", "JA3.1", "XX2.1", "CM1.1"])
    (r,) = rows
    assert (r["tool_id"], r["run_accession"]) == ("ltrdenovo", "fAaaBbb1")
    assert bed_rows(out) == ["CM1.1", "CM2.1", "JA3.1", "CM1.1"]       # order kept, other rows gone
    assert r["same_sequences"] == (
        f"kept 4 rows on 3 sequences of {ACC}; dropped 3 rows on 2 sequence names "
        "that are not in it; all 2 chromosomes have rows")
    assert dropped(out) == {"XX1.1": 2, "XX2.1": 1}


def test_a_mixed_file_that_misses_a_chromosome_is_left_out(tmp_path, monkeypatch):
    rows, out, logs = run_fetch(tmp_path, monkeypatch, ["CM1.1", "XX1.1", "JA3.1"])
    assert rows == []
    assert any("left out" in m and "1 of the 2 chromosomes" in m for m in logs)
    assert dropped(out) == {"XX1.1": 1}
    assert bed_rows(out) == ["CM1.1", "XX1.1", "JA3.1"]                # nothing is filtered then


def test_a_file_with_assembly_sequences_only_keeps_every_row(tmp_path, monkeypatch):
    rows, out, logs = run_fetch(tmp_path, monkeypatch, ["CM1.1", "CM2.1", "CM2.1"])
    (r,) = rows
    assert r == {"tool_id": "ltrdenovo", "bed": f"beds/{ACC}.ltrdenovo.bed", "version": "5.1.1",
                 "run_accession": "fAaaBbb1", "source_url": r["source_url"], "source_checksum": "md5",
                 "converter": "scripts/ltrdenovogff2bed.py",
                 "same_sequences": f"kept 3 rows on 2 sequences of {ACC}; no row dropped; "
                                   "all 2 chromosomes have rows"}
    assert r["source_url"].endswith("fAaaBbb1_NGSEPLTRS.gff")
    assert bed_rows(out) == ["CM1.1", "CM2.1", "CM2.1"]
    assert dropped(out) == {}


def test_a_name_of_the_partner_counts_as_a_sequence_of_the_assembly(tmp_path, monkeypatch):
    # NC_1.1 and NC_2.1 are the RefSeq names of CM1.1 and CM2.1; only the partner's table knows them.
    rows, out, logs = run_fetch(tmp_path, monkeypatch, ["NC_1.1", "NC_2.1", "NW_9.1"],
                                extra=["--alias", HUB_ALIAS, "--partner", "GCF_000000005.1",
                                       "--partner-alias", PARTNER_ALIAS])
    (r,) = rows
    assert bed_rows(out) == ["NC_1.1", "NC_2.1"]
    assert "kept 2 rows on 2 sequences" in r["same_sequences"]
    assert "dropped 1 rows on 1 sequence names" in r["same_sequences"]
    assert "2 of the kept names are named as in GCF_000000005.1" in r["same_sequences"]
    assert dropped(out) == {"NW_9.1": 1}                               # pairs with a name the hub lacks
    assert (out / "chromAlias.txt").exists()                           # the build needs the two names


def test_a_file_with_no_sequence_of_the_assembly_is_left_out(tmp_path, monkeypatch):
    rows, out, logs = run_fetch(tmp_path, monkeypatch, ["XX1.1", "XX2.1"])
    assert rows == []
    assert any("holds no sequence of " + ACC in m for m in logs)


def test_without_a_chromosome_list_the_file_is_left_out(tmp_path, monkeypatch):
    # No --chromosomes and no sequence report: the script does not fall back on chrom.sizes.
    monkeypatch.setattr(fetch, "chromosome_names", lambda acc, source=None: None)
    rows, out, logs = run_fetch(tmp_path, monkeypatch, ["CM1.1", "CM2.1"], chromosomes=None)
    assert rows == []
    assert any("could not be read" in m for m in logs)


def test_the_chromosomes_of_the_sequence_report_leave_out_organelles_and_scaffolds(monkeypatch):
    import io
    import json
    page = {"reports": [
        {"genbank_accession": "CM1.1", "refseq_accession": "NC_1.1", "role": "assembled-molecule",
         "assigned_molecule_location_type": "Chromosome", "chr_name": "1"},
        {"genbank_accession": "CM2.1", "role": "assembled-molecule",
         "assigned_molecule_location_type": "Chromosome", "chr_name": "2"},
        {"genbank_accession": "CM4.1", "role": "assembled-molecule",
         "assigned_molecule_location_type": "Mitochondrion", "chr_name": "MT"},
        {"genbank_accession": "JA3.1", "role": "unplaced-scaffold", "chr_name": "Un"}]}
    monkeypatch.setattr(fetch, "http", lambda url, method="GET": io.StringIO(json.dumps(page)))
    assert fetch.chromosome_names("GCA_000000005.1") == [("CM1.1", "NC_1.1"), ("CM2.1",)]
