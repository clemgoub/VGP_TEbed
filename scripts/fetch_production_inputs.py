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
accession the product is named by, its URL and the md5 of the downloaded
object. A tool whose product is not there gets no row, so it is absent from
the build.

`vgptrack build --runs <out>/runs.tsv` reads the table. This script is meant
to be the only writer of run tables for production builds: the build checks
the declared source of every input, and cannot check that a BED was
converted from that URL.

Standard library only.
"""
import argparse
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
import urllib.error
import urllib.request

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GENOMEARK = "https://genomeark.s3.amazonaws.com/"
REPEATS = "downstream_analyses/repeats/"
GENARK = "https://hgdownload.soe.ucsc.edu/hubs/"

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


def genark_dir(acc):
    m = re.match(r"(GC[AF])_(\d{3})(\d{3})(\d{3})\.\d+$", acc)
    return f"{GENARK}{m.group(1)}/{m.group(2)}/{m.group(3)}/{m.group(4)}/{acc}/bbi/"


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


def known_sequences(sizes, alias):
    names = {l.split("\t")[0] for l in open(sizes) if l.strip()}
    if alias:
        for l in open(alias):
            if not l.startswith("#"):
                names.update(x for x in l.rstrip("\n").split("\t") if x)
    return names


def sequence_statement(bed, names, acc):
    """A same-sequences statement, when every sequence of the BED is one of
    the assembly's. Empty otherwise: the build then refuses the row."""
    seen = set()
    with open(bed) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                seen.add(line.split("\t", 1)[0])
    if seen and seen <= names:
        return f"all {len(seen)} sequence names of the BED are sequences of {acc}"
    return ""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--assembly", required=True, help="GCA_ or GCF_ accession")
    ap.add_argument("--tolid", default="",
                    help="ToLID of the assembly (fGobNig1); the NGSEP product "
                         "is named by it. Without it NGSEP is not looked for")
    ap.add_argument("--sizes", required=True, help="chrom.sizes of the assembly")
    ap.add_argument("--alias", help="chromAlias.txt of the assembly")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--only", help="comma-separated tool ids (default: all)")
    args = ap.parse_args()

    raw_dir = os.path.join(args.out, "raw")
    bed_dir = os.path.join(args.out, "beds")
    work = os.path.join(args.out, "work")
    for d in (raw_dir, bed_dir, work):
        os.makedirs(d, exist_ok=True)
    names = known_sequences(args.sizes, args.alias)
    only = set(args.only.split(",")) if args.only else None
    rows, absent = [], []
    for prod in PRODUCTS:
        tool = prod["tool"]
        if only and tool not in only:
            continue
        url = locate(prod, args.assembly, args.tolid)
        if url is None:
            absent.append(tool)
            log(f"{tool}: no product found, left out of the run table")
            continue
        log(f"{tool}: {url}")
        raw = os.path.join(raw_dir, os.path.basename(url))
        md5 = download(url, raw)
        bed = os.path.join(bed_dir, f"{args.assembly}.{tool}.bed")
        converter = convert(prod["convert"], raw, bed, args, work)
        named = args.assembly if prod["named_by"] == "acc" else args.tolid
        statement = "" if named == args.assembly else sequence_statement(
            bed, names, args.assembly)
        if named != args.assembly and not statement:
            # The product is named by something else than the accession, and
            # some of its sequences are not this assembly's. Whether every
            # sequence of the assembly was part of the run cannot be told
            # from the file, so the tool is left out.
            absent.append(tool)
            log(f"  left out: {os.path.basename(url)} is named by {named!r} and "
                f"holds sequences that are not in {args.assembly}")
            continue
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
    log(f"wrote {table}: {len(rows)} tool(s)"
        + (f"; no product for {', '.join(absent)}" if absent else ""))


if __name__ == "__main__":
    main()
