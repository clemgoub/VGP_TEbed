#!/usr/bin/env python3
"""Fetch the production repeat annotations of one assembly and write its run table.

    python scripts/fetch_production_inputs.py \\
        --assembly GCA_951799975.1 --tolid fGobNig1 \\
        --sizes data/GCA_951799975.1.chrom.sizes \\
        --alias data/GCA_951799975.1.chromAlias.txt \\
        --out production/GCA_951799975.1

For each tool of the PRODUCTS table below, the script looks for the product
on GenomeArk (or on UCSC GenArk for TRF and WindowMasker), downloads it to
<out>/raw/, converts it to BED16 in <out>/beds/ with the repository's
converter, and adds one row to <out>/runs.tsv: tool, BED, version, the
accession the tool ran on, the product's URL and the md5 of the downloaded
object. A tool whose product is not there gets no row, so it is absent from
the build.

The accession of the run is the one in the file name, except for a ported
RepeatModeler2 run. The depositor copied those files to the name of a later
accession with the same nuclear sequences, and `ported_runs.tsv` on GenomeArk
gives the accession the tools ran on (docs/TRACKER.md, "Ported runs and
superseded versions"). The script then writes that accession in the row, with
a same_sequences statement. Without the manifest it treats no run as ported.

A GenBank accession and its RefSeq partner name the same sequences
differently (CM026776.1 and NC_087264.1), and the alias table of a UCSC hub
does not always list both. The script handles two cases with the partner
that NCBI pairs with the assembly (or --partner):

- it looks under the partner's accession for a GenomeArk product that is not
  filed under the assembly's. The row then carries the partner accession and
  a same_sequences statement;
- when a BED holds names that chrom.sizes and --alias do not know, the script
  reads the partner's alias table on UCSC GenArk (or --partner-alias). It
  accepts a name only when a row of that table pairs it, in the genbank and
  refseq columns, with a name the assembly has.

When a run on the partner has rows on an organelle sequence of the partner
that the assembly lacks (a mitochondrion), the script drops those rows, says
so in the same_sequences statement and lists them in
<out>/<tool>.dropped_sequences.tsv. The organelles come from the NCBI sequence
report of the partner, or from --partner-organelles. Any other unknown name
still leaves the run out.

It writes the accepted names to <out>/chromAlias.txt, after the lines of
--alias. Pass that file to `vgptrack build --alias`. The file is written only
when a name was accepted. --alias may be that same file: its lines are read
before it is rewritten.

The NGSEP file is named by ToLID and often holds, beside the sequences of the
assembly, sequences of another accession. The script keeps the rows on
sequences of the assembly and drops the others, on one condition: every
chromosome of the assembly has at least one row. When a chromosome has none,
the file does not show whether NGSEP ran on it and made no call or did not
run on it, so the script leaves NGSEP out. This is the rule of the deposition tracker for a file named by
ToLID (docs/TRACKER.md, status table). The chromosomes come from the NCBI
sequence report of the assembly, or from --chromosomes. The script writes the
dropped names to <out>/ltrdenovo.dropped_sequences.tsv.

`vgptrack build --runs <out>/runs.tsv` reads the table. This script is meant
to be the only writer of run tables for production builds: the build checks
the declared source of every input, and cannot check that a BED was
converted from that URL.

Standard library only.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GENOMEARK = "https://genomeark.s3.amazonaws.com/"
REPEATS = "downstream_analyses/repeats/"
GENARK = "https://hgdownload.soe.ucsc.edu/hubs/"
PORTED_RUNS = (GENOMEARK + REPEATS
               + "systematic_annotations/RepeatModeler-v2.0.8/ported_runs.tsv")
PORTED_TOOL = "rm2"     # the manifest covers the products of this tool
NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"

# tool_id, repository, key (or a regex to find under `prefix`), version,
# what names the product, converter
PRODUCTS = [
    dict(tool="rm2", repo="genomeark", version="2.0.8", named_by="acc",
         key=REPEATS + "systematic_annotations/RepeatModeler-v2.0.8/RepeatMasker/{acc}.fa.out",
         convert="rmout"),
    dict(tool="edta", repo="genomeark", version="2.3.2", named_by="acc",
         key=REPEATS + "systematic_annotations/EDTA-v2.3.2/{acc}/{acc}.fa.mod.EDTA.TEanno.gff3",
         convert="edta"),
    dict(tool="pantera", repo="genomeark", version="NA", named_by="acc",
         prefix=REPEATS + "panteraGA/{acc}/",
         find=r"\.panteraGA\.fa\.out\.gz$", convert="rmout"),
    dict(tool="fastan", repo="genomeark", version="NA", named_by="acc",
         key=REPEATS + "FasTAN/{acc}.fa.tan.1aln.bed", convert="fastan"),
    dict(tool="ltrdenovo", repo="genomeark", version="5.1.1", named_by="tolid",
         key=REPEATS + "systematic_annotations/NGSEPLTRSv511/{tolid}_NGSEPLTRS.gff",
         convert="ltrdenovo"),
    dict(tool="fastltr", repo="genomeark", version="NA", named_by="acc",
         key=REPEATS + "systematic_annotations/FastLTR-RepeatMasker/{acc}.fa.mod.out",
         convert="rmout_renamed"),
    dict(tool="repet", repo="genomeark", version="NA", named_by="acc",
         prefix=REPEATS + "systematic_annotations/REPET/{acc}/",
         find=r"\.gff\.gz$", convert="repet"),
    dict(tool="satellome", repo="genomeark", version="NA", named_by="acc",
         prefix=REPEATS + "systematic_annotations/Satellome/10kb/{acc}",
         find=r"\.10kb\.bed$", convert="satellome"),
    dict(tool="trf", repo="genark", version="NA", named_by="acc",
         find=r"\.simpleRepeat\.bb$", convert="simplerepeat"),
    dict(tool="windowmasker", repo="genark", version="NA", named_by="acc",
         find=r"\.windowMasker\.bb$", convert="windowmasker"),
]

# Molecule types that NCBI gives to organelle sequences. A chromosome is a
# sequence with the role `assembled-molecule` that is not one of these
# (tracker/build_tracker.py uses the same definition).
ORGANELLE = ("Mitochondrion", "Chloroplast", "Apicoplast", "Plastid", "Kinetoplast")

RUN_COLS = ["tool_id", "bed", "version", "run_accession", "source_url",
            "source_checksum", "converter", "same_sequences"]


def log(msg):
    print(msg, flush=True)


def http(url, method="GET"):
    req = urllib.request.Request(url, method=method,
                                 headers={"User-Agent": "vgptrack-fetch"})
    return urllib.request.urlopen(req, timeout=120)


def s3_keys(prefix):
    """Keys of the GenomeArk bucket under *prefix* (one page is enough here)."""
    url = f"{GENOMEARK}?list-type=2&max-keys=1000&prefix={prefix}"
    with http(url) as r:
        return re.findall(r"<Key>([^<]+)</Key>", r.read().decode())


def load_ported(source):
    """The manifest of ported runs: {accession in the file names: row}.
    *source* is a URL or a local path. When the manifest does not exist (HTTP
    403 or 404, no file), no run is ported.
    tracker/build_tracker.py reads the same file with its own copy of this
    function."""
    try:
        if re.match(r"https?://", source):
            with http(source) as r:
                txt = r.read().decode("utf-8-sig")
        else:
            with open(source, encoding="utf-8-sig") as fh:
                txt = fh.read()
    except (urllib.error.HTTPError, FileNotFoundError) as e:
        if isinstance(e, urllib.error.HTTPError) and e.code not in (403, 404):
            raise
        why = f"HTTP {e.code}" if isinstance(e, urllib.error.HTTPError) else "no such file"
        log(f"no manifest of ported runs at {source} ({why}): "
            "no run is treated as ported")
        return {}
    acc_re = re.compile(r"GC[AF]_\d{9}\.\d+$")
    ported = {}
    lines = [l for l in txt.splitlines() if l.strip() and not l.startswith("#")]
    for r in csv.DictReader(lines, delimiter="\t"):
        r = {k.strip(): (v or "").strip() for k, v in r.items() if k}
        acc, run = r.get("accession", ""), r.get("run_accession", "")
        if (not acc_re.match(acc) or not acc_re.match(run) or acc == run
                or acc in ported):
            log(f"  ported runs: row skipped (accession {acc!r}, "
                f"run_accession {run!r})")
            continue
        ported[acc] = r
    log(f"ported runs: {len(ported)} accession(s) in {source}")
    return ported


def genark_hub(acc):
    m = re.match(r"(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+$", acc)
    return f"{GENARK}{m.group(1)}/{m.group(2)}/{m.group(3)}/{m.group(4)}/{acc}/"


def genark_dir(acc):
    return genark_hub(acc) + "bbi/"


def paired_accession(acc):
    """The GenBank or RefSeq accession that NCBI pairs with *acc*, or None.
    NCBI pairs the two independently of their version numbers
    (GCA_009914755.4 with GCF_009914755.1), so the script asks NCBI and does
    not derive the partner from the accession."""
    try:
        with http(NCBI + acc + "/dataset_report") as r:
            reports = json.load(r).get("reports", [])
    except (urllib.error.URLError, ValueError) as e:
        log(f"partner accession of {acc}: NCBI lookup failed ({e})")
        return None
    rep = next((x for x in reports if x.get("accession") == acc), {})
    return (rep.get("paired_accession")
            or (rep.get("assembly_info", {}).get("paired_assembly") or {}).get("accession"))


def chromosome_names(acc, source=None):
    """The chromosomes of *acc*, one tuple of names per chromosome, or None
    when they cannot be read.

    *source* is a local file with one chromosome per line; a line can give
    several names of the same chromosome, separated by tabs. Without it the
    script reads the NCBI sequence report of *acc* and keeps the sequences
    with the role `assembled-molecule` that are not organelles. Each tuple
    then holds the GenBank and the RefSeq name."""
    if source:
        try:
            with open(source) as fh:
                rows = [tuple(x for x in l.rstrip("\n").split("\t") if x)
                        for l in fh if l.strip() and not l.startswith("#")]
        except FileNotFoundError:
            log(f"chromosomes of {acc}: no file {source}")
            return None
        return [r for r in rows if r] or None
    out, token = [], None
    try:
        while True:
            url = NCBI + acc + "/sequence_reports?page_size=1000" + (
                "&page_token=" + urllib.parse.quote(token) if token else "")
            with http(url) as r:
                page = json.load(r)
            for rec in page.get("reports", []):
                if (rec.get("role") == "assembled-molecule"
                        and rec.get("assigned_molecule_location_type") not in ORGANELLE
                        and rec.get("chr_name") != "MT"):
                    out.append(tuple(x for x in (rec.get("genbank_accession"),
                                                 rec.get("refseq_accession")) if x))
            token = page.get("next_page_token")
            if not token:
                break
    except (urllib.error.URLError, ValueError) as e:
        log(f"chromosomes of {acc}: NCBI sequence report failed ({e})")
        return None
    return out or None


def organelle_names(acc, source=None):
    """The names of the organelle sequences of *acc* (the mitochondrion, a
    plastid), or None when they cannot be read. An empty set means that the
    accession has none.

    *source* is a local file with one name per line. Without it the script
    reads the NCBI sequence report of *acc* and keeps the GenBank and RefSeq
    names of the sequences that chromosome_names() sets aside as organelles."""
    if source:
        try:
            with open(source) as fh:
                return {x for l in fh if l.strip() and not l.startswith("#")
                        for x in l.rstrip("\n").split("\t") if x}
        except FileNotFoundError:
            log(f"organelles of {acc}: no file {source}")
            return None
    out, token = set(), None
    try:
        while True:
            url = NCBI + acc + "/sequence_reports?page_size=1000" + (
                "&page_token=" + urllib.parse.quote(token) if token else "")
            with http(url) as r:
                page = json.load(r)
            for rec in page.get("reports", []):
                if (rec.get("assigned_molecule_location_type") in ORGANELLE
                        or rec.get("chr_name") == "MT"):
                    out.update(x for x in (rec.get("genbank_accession"),
                                           rec.get("refseq_accession")) if x)
            token = page.get("next_page_token")
            if not token:
                break
    except (urllib.error.URLError, ValueError) as e:
        log(f"organelles of {acc}: NCBI sequence report failed ({e})")
        return None
    return out


def read_text(source):
    """Text of a URL or a local file, or None when it does not exist."""
    try:
        if re.match(r"https?://", source):
            with http(source) as r:
                return r.read().decode("utf-8", "replace")
        with open(source, encoding="utf-8", errors="replace") as fh:
            return fh.read()
    except (urllib.error.HTTPError, FileNotFoundError):
        return None


ADDED_MARK = "added by scripts/fetch_production_inputs.py"


def strip_added_names(text):
    """An alias table without the block this script appended to it earlier.

    The block starts at the comment line that holds ADDED_MARK and runs to the
    end of the file. Removing it lets the script take its own output as
    --alias without writing the added names twice.
    """
    lines = text.splitlines(keepends=True)
    for i, line in enumerate(lines):
        if line.startswith("#") and ADDED_MARK in line:
            return "".join(lines[:i])
    return text


def primary_names(sizes, alias):
    """{name: primary name} for every sequence name the assembly has: the
    names of chrom.sizes, and the aliases of --alias (first column primary,
    as vgptrack.ingest.load_chrom_alias reads it)."""
    names = {l.split("\t")[0]: l.split("\t")[0] for l in open(sizes) if l.strip()}
    if alias:
        for l in open(alias):
            if not l.startswith("#") and l.strip():
                f = l.rstrip("\n").split("\t")
                for x in f:
                    if x:
                        names.setdefault(x, f[0])
    return names


def partner_names(text, names):
    """{name: primary name} for the names that the partner's alias table adds.

    *text* is a UCSC chromAlias.txt whose header names a `genbank` and a
    `refseq` column. A row adds a name only when one of these two cells is a
    name the assembly already has (*names*); the other cell then names the
    same sequence. Rows that pair two unknown names, and all other columns
    (`assembly`, `ucsc`, ...), add nothing: `chr1` or `SUPER_1` can name
    another sequence in the partner."""
    lines = text.splitlines()
    header = next((l for l in lines if l.startswith("#")), "")
    cols = header.lstrip("# ").rstrip("\n").split("\t")
    if "genbank" not in cols or "refseq" not in cols:
        return {}
    gb, rs = cols.index("genbank"), cols.index("refseq")
    added = {}
    for l in lines:
        f = l.split("\t")
        if l.startswith("#") or len(f) <= max(gb, rs) or not f[gb] or not f[rs]:
            continue
        for known, new in ((f[gb], f[rs]), (f[rs], f[gb])):
            if known in names and new not in names:
                added[new] = names[known]
    return added


def bed_names(bed):
    seen = set()
    with open(bed) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                seen.add(line.split("\t", 1)[0])
    return seen


def locate(prod, acc, tolid):
    """URL of the product, or None when the repository does not hold it."""
    if prod["repo"] == "genark":
        base = genark_dir(acc)
        try:
            with http(base) as r:
                names = re.findall(r'href="([^"]+)"', r.read().decode())
        except urllib.error.HTTPError:
            return None
        hits = [n for n in names if re.search(prod["find"], n)]
        return base + hits[0] if len(hits) == 1 else None
    if "key" in prod:
        if "{tolid}" in prod["key"] and not tolid:
            return None
        key = prod["key"].format(acc=acc, tolid=tolid)
        return GENOMEARK + key if key in s3_keys(key) else None
    hits = [k for k in s3_keys(prod["prefix"].format(acc=acc))
            if re.search(prod["find"], k)]
    return GENOMEARK + hits[0] if len(hits) == 1 else None


def download(url, dest):
    """Download *url* unless *dest* already has the size the server reports.
    Returns the md5 of the file."""
    with http(url, "HEAD") as r:
        size = int(r.headers.get("Content-Length", -1))
    if not (os.path.exists(dest) and os.path.getsize(dest) == size):
        log(f"  downloading {url} ({size:,} bytes)")
        with http(url) as r, open(dest + ".part", "wb") as fh:
            shutil.copyfileobj(r, fh, 1 << 20)
        os.replace(dest + ".part", dest)
    else:
        log(f"  already here: {os.path.basename(dest)} ({size:,} bytes)")
    h = hashlib.md5()
    with open(dest, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(cmd, stdin=None, stdout=None):
    r = subprocess.run(cmd, stdin=stdin, stdout=stdout, stderr=subprocess.PIPE)
    if r.returncode:
        sys.exit(f"error: {' '.join(map(str, cmd))}\n{r.stderr.decode()[-2000:]}")


def script(name):
    return os.path.join(REPO, "scripts", name)


def convert(kind, raw, bed, args, work):
    """Convert one downloaded product to BED16. Returns the converter named
    in the run table."""
    py = sys.executable
    if kind in ("rmout", "rmout_renamed"):
        src = raw
        if raw.endswith(".gz"):
            src = os.path.join(work, os.path.basename(raw)[:-3])
            with gzip.open(raw, "rb") as fi, open(src, "wb") as fo:
                shutil.copyfileobj(fi, fo, 1 << 20)
        if kind == "rmout":
            run([py, script("rmout2bed.py"), src, "-o", bed])
            return "scripts/rmout2bed.py"
        # The FastLTR .out names sequences by the short ids of EDTA's .fa.mod.
        # infer_rm_rename.py recovers the assembly names from sequence
        # lengths; sequences it cannot place are dropped (docs/FASTLTR.md).
        raw_map = os.path.join(work, "fastltr.rename_raw.tsv")
        run([py, script("infer_rm_rename.py"), src, args.sizes, "-o", raw_map])
        rename = os.path.join(work, "fastltr.rename.tsv")
        with open(raw_map) as fi, open(rename, "w") as fo:
            fo.writelines(l for l in fi if "AMBIGUOUS" not in l)
        run([py, script("rmout2bed.py"), src, "--rename", rename,
             "--drop-unmapped", "-o", bed])
        return "scripts/infer_rm_rename.py + scripts/rmout2bed.py --drop-unmapped"
    if kind == "edta":
        run([py, script("edtagff2bed.py"), raw, "-o", bed])
        return "scripts/edtagff2bed.py"
    if kind == "fastan":
        run([py, script("fastan2bed.py"), raw, "-o", bed])
        return "scripts/fastan2bed.py"
    if kind == "ltrdenovo":
        run([py, script("ltrdenovogff2bed.py"), raw, "-o", bed])
        return "scripts/ltrdenovogff2bed.py"
    if kind in ("repet", "satellome"):
        conv = {"repet": "repetgff2bed.py", "satellome": "satellome2bed.py"}[kind]
        run([py, script(conv), raw, "-o", bed])
        return f"scripts/{conv}"
    conv = {"simplerepeat": "simplerepeat2bed.py",
            "windowmasker": "windowmasker2bed.py"}[kind]
    dump = os.path.join(work, os.path.basename(raw) + ".bed")
    with open(dump, "wb") as fo:
        run([os.path.join(REPO, "bin", "bigBedToBed"), raw, "stdout"], stdout=fo)
    run([py, script(conv), dump, "-o", bed])
    os.remove(dump)
    return f"bin/bigBedToBed + scripts/{conv}"


def sequence_statement(bed, names, acc):
    """A same-sequences statement, when every sequence of the BED is one of
    the assembly's. Empty otherwise: the build then refuses the row."""
    seen = bed_names(bed)
    if seen and seen <= set(names):
        return f"all {len(seen)} sequence names of the BED are sequences of {acc}"
    return ""


def filter_counts(bed, names, chroms):
    """What a file named by ToLID holds, against the assembly.

    *names* maps every known sequence name to the primary name of the
    assembly; *chroms* is the result of chromosome_names(). Returns a dict:
    rows and names kept and dropped (`dropped` maps a name to its row count),
    the number of chromosomes with a row, their total, and the chromosomes
    that neither chrom.sizes nor the alias tables know (`unplaced`)."""
    rows = {}
    with open(bed) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                n = line.split("\t", 1)[0]
                rows[n] = rows.get(n, 0) + 1
    kept = {n: c for n, c in rows.items() if n in names}
    dropped = {n: c for n, c in rows.items() if n not in names}
    primaries = [next((names[x] for x in c if x in names), None) for c in chroms]
    present = {names[n] for n in kept}
    return {"kept_rows": sum(kept.values()), "kept_names": len(kept),
            "dropped_rows": sum(dropped.values()), "dropped": dropped,
            "chr_with_rows": sum(1 for p in primaries if p in present),
            "chr_total": len(chroms),
            "unplaced": [c[0] for c, p in zip(chroms, primaries) if p is None]}


def drop_other_sequences(bed, names):
    """Rewrite *bed* with only the rows on sequences of the assembly."""
    with open(bed) as fi, open(bed + ".part", "w") as fo:
        fo.writelines(l for l in fi if l.startswith("#") or not l.strip()
                      or l.split("\t", 1)[0] in names)
    os.replace(bed + ".part", bed)


def filter_statement(c, acc):
    """The same_sequences statement of a filtered file, from filter_counts()."""
    dropped = (f"dropped {c['dropped_rows']:,} rows on {len(c['dropped']):,} "
               f"sequence names that are not in it" if c["dropped"]
               else "no row dropped")
    return (f"kept {c['kept_rows']:,} rows on {c['kept_names']:,} sequences of "
            f"{acc}; {dropped}; all {c['chr_total']:,} chromosomes have rows")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", required=True, help="GCA_ or GCF_ accession")
    ap.add_argument("--tolid", default="",
                    help="ToLID of the assembly (fGobNig1); the NGSEP product "
                         "is named by it. Without it NGSEP is not looked for. "
                         "Rows of the NGSEP file on sequences that are not in "
                         "the assembly are dropped")
    ap.add_argument("--sizes", required=True, help="chrom.sizes of the assembly")
    ap.add_argument("--alias", help="chromAlias.txt of the assembly")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--only", help="comma-separated tool ids (default: all)")
    ap.add_argument("--partner",
                    help="GenBank or RefSeq partner of the assembly (default: "
                         "the accession NCBI pairs with it; 'none' for no "
                         "partner)")
    ap.add_argument("--partner-alias",
                    help="chromAlias.txt of the partner, URL or local file "
                         "(default: its UCSC GenArk hub)")
    ap.add_argument("--partner-organelles",
                    help="local file with the organelle sequence names of the "
                         "partner, one per line (default: its NCBI sequence "
                         "report). Rows of a run on the partner that sit on "
                         "them are dropped when the assembly lacks them")
    ap.add_argument("--chromosomes",
                    help="local file with the chromosomes of the assembly, one "
                         "per line (default: the NCBI sequence report). The "
                         "NGSEP file is used only when each has a row")
    ap.add_argument("--ported-runs", default=PORTED_RUNS,
                    help="manifest of ported RepeatModeler2 runs, URL or "
                         "local file (default: ported_runs.tsv on GenomeArk)")
    args = ap.parse_args()

    raw_dir = os.path.join(args.out, "raw")
    bed_dir = os.path.join(args.out, "beds")
    work = os.path.join(args.out, "work")
    for d in (raw_dir, bed_dir, work):
        os.makedirs(d, exist_ok=True)
    names = primary_names(args.sizes, args.alias)
    partner = {"acc": args.partner, "names": None, "used": {}}

    def partner_acc():
        if partner["acc"] is None:
            partner["acc"] = paired_accession(args.assembly) or "none"
            log(f"partner of {args.assembly} at NCBI: {partner['acc']}")
        return None if partner["acc"] == "none" else partner["acc"]

    def partner_label():
        return partner_acc() or "the partner"

    def resolve_with_partner(bed):
        """Names of the BED that only the partner's alias table knows."""
        unknown = bed_names(bed) - set(names)
        if not unknown or not (args.partner_alias or partner_acc()):
            return 0
        if partner["names"] is None:
            src = args.partner_alias or (
                genark_hub(partner_acc()) + partner_acc() + ".chromAlias.txt")
            text = read_text(src)
            partner["names"] = partner_names(text, names) if text else {}
            partner["source"] = src
            log(f"  alias table of the partner: {src}"
                + ("" if text else " (not found)"))
        found = {n: partner["names"][n] for n in unknown if n in partner["names"]}
        partner["used"].update(found)
        names.update(found)
        return len(found)

    def filtered(tool, bed, n_partner):
        """Apply the rule for a file named by ToLID. Returns the
        same_sequences statement and an empty string, or an empty statement
        and the reason why the tool is left out."""
        chroms = chromosome_names(args.assembly, args.chromosomes)
        if not chroms:
            return "", (f"cannot be checked: the chromosomes of {args.assembly} "
                        "could not be read")
        c = filter_counts(bed, names, chroms)
        listing = os.path.join(args.out, f"{tool}.dropped_sequences.tsv")
        with open(listing, "w") as fh:
            fh.write("sequence\trows\n")
            for name, n in sorted(c["dropped"].items()):
                fh.write(f"{name}\t{n}\n")
        log(f"  kept {c['kept_rows']:,} rows on {c['kept_names']:,} sequence "
            f"names of {args.assembly}; {c['dropped_rows']:,} rows on "
            f"{len(c['dropped']):,} other names ({os.path.basename(listing)}); "
            f"{c['chr_with_rows']:,} of {c['chr_total']:,} chromosomes have rows")
        if not c["kept_rows"]:
            return "", f"holds no sequence of {args.assembly}"
        if c["unplaced"]:
            return "", (f"cannot be checked: {len(c['unplaced']):,} chromosome(s) "
                        f"of {args.assembly} are not in chrom.sizes or the alias "
                        f"tables (first: {c['unplaced'][0]})")
        if c["chr_with_rows"] < c["chr_total"]:
            return "", (f"has rows on {c['chr_with_rows']:,} of the "
                        f"{c['chr_total']:,} chromosomes of {args.assembly}")
        if c["dropped"]:
            drop_other_sequences(bed, names)
        statement = filter_statement(c, args.assembly)
        if n_partner:
            statement += (f"; {n_partner:,} of the kept names are named as in "
                          f"{partner_label()} and resolved through its alias table")
        return statement, ""

    def drop_partner_organelles(tool, bed):
        """Drop the rows of a run on the partner that sit on organelle
        sequences of the partner, when no other name of the BED is unknown.
        The partner can hold a mitochondrion that the assembly lacks.
        -> a note for the same_sequences statement, or "" when nothing was
        dropped."""
        counts = {}
        with open(bed) as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    n = line.split("\t", 1)[0]
                    if n not in names:
                        counts[n] = counts.get(n, 0) + 1
        if not counts:
            return ""
        if partner.get("organelles") is None:
            partner["organelles"] = organelle_names(
                partner_acc(), args.partner_organelles) or set()
        if not set(counts) <= partner["organelles"]:
            return ""
        drop_other_sequences(bed, names)
        listing = os.path.join(args.out, f"{tool}.dropped_sequences.tsv")
        with open(listing, "w") as fh:
            fh.write("sequence\trows\n")
            for name, n in sorted(counts.items()):
                fh.write(f"{name}\t{n}\n")
        note = (f"dropped {sum(counts.values()):,} rows on {len(counts):,} "
                f"organelle sequence(s) of {partner_label()} that are not in "
                f"{args.assembly} ({', '.join(sorted(counts))})")
        log(f"  {note} ({os.path.basename(listing)})")
        return note

    only = set(args.only.split(",")) if args.only else None
    rows, absent = [], []
    ported = (load_ported(args.ported_runs)
              if not only or PORTED_TOOL in only else {})
    for prod in PRODUCTS:
        tool = prod["tool"]
        if only and tool not in only:
            continue
        url = locate(prod, args.assembly, args.tolid)
        file_acc = args.assembly
        if (url is None and prod["repo"] == "genomeark"
                and prod["named_by"] == "acc" and partner_acc()):
            url = locate(prod, partner_acc(), args.tolid)
            file_acc = partner_acc()
        if url is None:
            absent.append(tool)
            log(f"{tool}: no product found, left out of the run table")
            continue
        log(f"{tool}: {url}")
        raw = os.path.join(raw_dir, os.path.basename(url))
        md5 = download(url, raw)
        bed = os.path.join(bed_dir, f"{args.assembly}.{tool}.bed")
        converter = convert(prod["convert"], raw, bed, args, work)
        named = file_acc if prod["named_by"] == "acc" else args.tolid
        port = ported.get(file_acc) if tool == PORTED_TOOL else None
        if port:
            # A ported run: the file carries this accession, and the manifest
            # gives the accession the tool ran on.
            named = port["run_accession"]
        n_partner = resolve_with_partner(bed)
        if n_partner:
            log(f"  {n_partner:,} sequence name(s) resolved through the alias "
                f"table of {partner_label()}")
        if prod["named_by"] == "tolid":
            statement, why = filtered(tool, bed, n_partner)
            if not statement:
                absent.append(tool)
                log(f"  left out: {os.path.basename(url)} {why}")
                continue
            n_partner = 0       # the statement already counts these names
        else:
            organelle_note = (drop_partner_organelles(tool, bed)
                              if file_acc != args.assembly and not port else "")
            statement = "" if named == args.assembly else sequence_statement(
                bed, names, args.assembly)
            if statement and organelle_note:
                statement += "; " + organelle_note
        if named != args.assembly and not statement:
            # The product was run on another accession and some of its
            # sequences are not this assembly's. Whether every sequence of the
            # assembly was part of the run cannot be told from the file, so
            # the tool is left out. A file named by ToLID is handled above.
            absent.append(tool)
            log(f"  left out: {os.path.basename(url)} "
                + (f"was run on {named}" if port else f"is named by {named!r}")
                + f" and holds sequences that are not in {args.assembly}")
            continue
        if statement and n_partner:
            statement += (f"; {n_partner} of them are named as in "
                          f"{partner_label()} and resolved through its alias table")
        if port:
            statement = (f"ported run on {named} (ported_runs.tsv, basis "
                         f"{port.get('basis') or 'not given'}); " + statement)
            log(f"  ported run: made on {named}, files named {file_acc}")
        elif file_acc != args.assembly:
            statement = (f"run on {file_acc}, the GenBank/RefSeq partner of "
                         f"{args.assembly}; " + statement)
        n = sum(1 for _ in open(bed))
        log(f"  {n:,} BED rows, md5 {md5}")
        rows.append([tool, os.path.join("beds", os.path.basename(bed)),
                     prod["version"], named, url, md5, converter, statement])
    table = os.path.join(args.out, "runs.tsv")
    with open(table, "w") as fh:
        fh.write("# Run table of " + args.assembly + ", written by "
                 "scripts/fetch_production_inputs.py. bed is relative to this file.\n")
        fh.write("\t".join(RUN_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    if partner["used"]:
        merged = os.path.join(args.out, "chromAlias.txt")
        # Read --alias before opening the output. --alias can be the file in
        # <out> itself; the script used to open that file for writing first,
        # and so lost the assembly's own alias lines.
        text = ""
        if args.alias:
            with open(args.alias) as src:
                text = strip_added_names(src.read())
        if text and not text.endswith("\n"):
            text += "\n"
        tmp = merged + ".tmp"
        with open(tmp, "w") as fh:
            fh.write(text)
            fh.write(f"# {len(partner['used'])} name(s) {ADDED_MARK} from the alias table "
                     f"of {partner_label()} ({partner['source']}): primary name, "
                     "name in the partner\n")
            for name, primary in sorted(partner["used"].items()):
                fh.write(f"{primary}\t{name}\n")
        os.replace(tmp, merged)
        log(f"wrote {merged}: pass it to `vgptrack build --alias`; it adds "
            f"{len(partner['used']):,} name(s) of {partner_label()} to "
            f"{args.alias or 'chrom.sizes'}")
    log(f"wrote {table}: {len(rows)} tool(s)"
        + (f"; no product for {', '.join(absent)}" if absent else ""))


if __name__ == "__main__":
    main()
