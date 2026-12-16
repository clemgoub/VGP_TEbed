# An integrated TE track for the Vertebrate Genomes Project

> ## ⚠️ Under active development — not for research use
>
> **This repository is a working prototype. Do not use these tracks or this
> pipeline as a source of repeat annotation for research.**
>
> - Output has **not been benchmarked** against a curated truth set. We do not
>   currently know its error rate.
> - The class vocabulary is **provisional** (`dfam-rm-2026.1-draft`) and will be
>   revised when the unified Dfam/Repbase classification is released. Class
>   labels may change.
> - Formats, field names and semantics **will change without notice** and
>   without migration paths.
> - Only **three assemblies** have been built end to end.
> - This is **not** the official VGP repeat annotation. It is a transparency
>   layer showing what existing tools currently say, published while the
>   official pipeline is being developed.
>
> Much of this code and documentation was AI-drafted and human-reviewed — see
> [AI usage disclosure](#ai-usage-disclosure).
>
> If you need repeat annotation for analysis today, run a tool you can cite and
> validate yourself. If you want to help us make this trustworthy, see
> [Contributing](#contributing).

---

## Purpose

Many repeat-annotation tools are run on Vertebrate Genomes Project assemblies,
and they disagree — about where repeats are, how far they extend, and what they
are. This project publishes those disagreements **as evidence rather than as a
verdict**.

Nothing is filtered on the basis of agreement. A locus called by one tool alone
is displayed as prominently as one called by all of them. Where tools disagree,
the disagreement is encoded in the display rather than resolved away.

This is deliberately *not* a merged annotation. Merging requires deciding whose
boundary and whose classification wins, and that decision is exactly what the
official pipeline is being built to make. Until then, the honest product is the
evidence.

## What it produces

A UCSC track hub (`hub.txt`, `genomes.txt` and one directory per assembly, also
loadable in IGV). The hub is named "VGP Repeats". An assembly has the last three
entries and, above them, the summaries it qualifies for:

| Entry | What it shows |
|---|---|
| **VGP Repeats (core)** | the Core summary, which counts the core tools only |
| **VGP Repeats (complete)** | the same tracks, counting every tool run on the assembly; a track is built only where its tool list differs from the Core one |
| **VGP Repeats (partial)** | replaces the two entries above on an assembly where a required tool was not run |
| **Tool Support** | per-base number of core tools calling a repeat, with the other tools stacked on top |
| **Support Fraction** | supporting tools as a fraction of the tools able to call the class, one line per summary |
| **Repeats by Tool** | each tool's full output, with the tool's own class label kept verbatim |

Each summary holds up to eight tracks. A lane with no tool run on the assembly
has no track. The element tracks are switched off in `config/display_styles.tsv`
since 2026-12-02, so a build with the shipped configuration writes the segment
tracks, the divergence track and the single-tool track:

| Track | What it shows |
|---|---|
| **seg: all / TE / tandem** | one feature per change of the supporting-tool set, labelled with the number of tools and coloured by class, lighter where fewer tools agree; hovering gives each tool's class and how deeply they agree |
| **elem: all / TE / tandem** | compact view: adjacent compatible segments merged into one feature per element, with thick/thin geometry showing where the tools agree on boundaries |
| **divergence** | divergence from the family consensus, RepeatMasker-style shading (dark = 0%, light = 40%+) |
| **single-tool** | intervals called by exactly one tool |

### Tiers and summaries

`config/tools.tsv` gives each tool a tier, and the build uses the tiers to
choose the summaries of an assembly:

| Tier | Tools | Rule |
|---|---|---|
| `core_required` | RepeatModeler2 (2.0.8 or later), EDTA, Pantera | all three must have run for a Core summary |
| `core` | FasTAN, TRF, WM+SDust | counted in Core when run |
| `extension` | fastLTR, NGSEP, Satellome, REPET | counted in Complete only |

- Core counts the tools of the first two tiers.
- Complete counts every tool run. The build writes it for a lane only when
  the lane's tool list differs from Core.
- Partial replaces both when a `core_required` tool was not run on the
  assembly. It counts every tool run.

### Lanes

Each summary is built for three lanes (`config/lanes.tsv`): all
tools, the TE tools, and the tandem tools. The counts in a lane use only that
lane's tools. WM+SDust is in the all-tools lane only. Its calls have no class,
so they add support and take no part in the class vote.

### Layouts

With `--layout per-assembly` (the default) the build writes only the tracks the
assembly has, so `trackDb.txt` differs between assemblies. UCSC told us on
2026-12-02 that this is accepted and that a track with no data should be left
out.

With `--layout uniform` every assembly directory has the same file names and the
same `trackDb.txt`. The Complete and Partial entries are both named "VGP Repeats
(all)", a track with no data on an assembly is a zero-item file, and
`trackDb.txt` sets `hideEmptySubtracks on`.

![The hub on the UCSC Genome Browser](report/ucsc_hub_view.png)

*An earlier version of the hub on the UCSC Genome Browser, 49 kb of black goby
chr15 (`OX637609.1`). Top to bottom: **Repeat Summary** (consensus class by
colour, thick block = the core every eligible tool agreed on, thin = full
extent); **Tool Support** and **Support Fraction** per-base signals;
**Divergence** rendered RepeatMasker-style (dark = 0%, light = 40%+);
**Single-tool Calls** marking where exactly one tool made the call; then all ten
per-tool tracks with each tool's unmodified output. This screenshot predates the
summary lanes and the Core and Complete summaries: its top track is the former
single Repeat Summary track.*

## Status

Three assemblies are built end to end. The first was `GCA_951799975.1`
(*Gobius niger*, black goby). `config/tools.tsv` lists ten tools, and the goby build of 2026-12-01
used nine of them: RepeatModeler2, EDTA, Pantera, FasTAN, fastLTR, REPET, Satellome,
TRF (simpleRepeat) and WM+SDust (WindowMasker). `scripts/fetch_production_inputs.py`
downloads every input from GenomeArk, or from the assembly's UCSC GenArk track
set for TRF and WM+SDust, and converts it to BED16, so the build reads no
local input file.

The three builds have no NGSEP track. In the goby's GenomeArk file, 3,309 of
7,284 rows sit on sequences that are not in `GCA_951799975.1`, and the fetch
script of that date left out a file with such rows. Since 16 December 2026 the
script drops those rows and keeps the file when every chromosome of the
assembly has a row (see the Quickstart). We have not rebuilt any assembly with
NGSEP.

All three `core_required` tools ran on the goby, and so did three extension
tools, so the build wrote a Core and a Complete summary:

| Summary | Lane | Tools | Segments | Elements | Covered |
|---|---|---|---|---|---|
| Core | all | 6 | 11,682,148 | 3,651,449 | 507.9 Mb |
| Core | TE | 3 | 3,899,020 | 2,174,804 | 430.3 Mb |
| Core | tandem | 2 | 460,205 | 258,110 | 101.1 Mb |
| Complete | all | 9 | 12,631,475 | 3,641,183 | 514.1 Mb |
| Complete | TE | 5 | 4,848,627 | 2,201,629 | 439.5 Mb |
| Complete | tandem | 3 | 461,015 | 257,939 | 101.2 Mb |

This table is from the build of 2026-12-01, which still wrote the element
tracks. It took 67 minutes and 30.4 GB of memory at its peak on a laptop, and
`hubCheck` reports no error on the result. We plan to run production builds on
an HPC cluster.

### Hosting

A test hub with three assemblies is served from GenomeArk. We built it on
2026-12-02 with the per-assembly layout and the element tracks off:

| Assembly | Summary | Tools counted | Build time |
|---|---|---|---|
| Black goby `GCA_951799975.1` | Core + Complete | 6 and 9 | 37 min |
| Spotted ratfish `GCA_035084275.1` | Core + Complete | 6 and 7 | 37 min |
| Plain spadefoot toad `GCF_027358695.1` | Partial | 6 | 13 min |

Each build used about 30 GB of memory at its peak. The toad has no
RepeatModeler2 2.0.8 run under its accession, which makes it Partial.

UCSC has
offered to copy the tracks to its own servers. We will ask for that once the
tracks are final, and serve the hubs from GenomeArk until then.

### Figures from an earlier build

The figures in this section come from a build with six tools (RepeatModeler2,
EDTA, Pantera, FasTAN, fastLTR, NGSEP) and one summary. They have not been
recomputed for the Core and Complete summaries.

| | |
|---|---|
| Assembly | 870.6 Mb |
| Covered by ≥1 tool | 464.0 Mb (53.3%) |
| Summary segments | 4,669,060 |
| Display features | 1,942,951 |
| Classified `repeat:TE*` / `repeat:tandem*` | 352.0 Mb / 61.2 Mb |
| Conflicted | 132.3 Mb |
| Mean divergence (over 427.1 Mb) | 12.17% |
| Validation | `hubCheck` clean |

Per-tool coverage, and the fraction no other tool calls:

| tool | covered | unique |
|---|---|---|
| RepeatModeler2 | 409.0 Mb | 60.4 Mb |
| EDTA | 322.3 Mb | 14.3 Mb |
| Pantera | 229.1 Mb | 2.2 Mb |
| FasTAN | 96.3 Mb | 32.5 Mb |
| fastLTR | 10.6 Mb | 0.01 Mb |
| NGSEP | 5.7 Mb | 0.15 Mb |

Adding tools in that order, the union saturates: 409.0 → 428.8 → 431.3 → 463.8
→ 463.9 → 464.0 Mb. Only FasTAN adds substantial new territory (+32.5 Mb),
because it is the only tandem-repeat specialist in the set. Pantera adds just
2.2 Mb of its own but has the lowest pairwise Jaccard among the three homology
tools (0.542 against RepeatModeler2, 0.526 against EDTA), so it contributes the
most independent *support* per bp.

The two LTR specialists behave very differently. fastLTR adds almost no
territory but 98.1% of what it calls falls on loci the summary independently
classifies as LTR — corroboration rather than extension. NGSEP overlaps
fastLTR at a Jaccard of only 0.102 (73.4% of its bp are not called by fastLTR
at all), yet just 37.3% of its territory is classified LTR by the consensus.
That figure splits sharply by detection method — 85.4% for its 228 structural
calls, 13.7% for its 2,876 homology calls — which is documented in
[docs/LTRDENOVO.md](docs/LTRDENOVO.md) and is worth understanding before
treating an NGSEP homology call as an LTR annotation.

Support is broadly distributed: 110 Mb rests on a single tool, 135 Mb on two,
185 Mb on three, 32 Mb on four, 1.6 Mb on five, and 0.01 Mb on all six.

These numbers describe **what the tools said**, not what is true. See
[Known limitations](docs/SPECIFICATION.md#9-known-limitations).

## Quickstart

Requires Python ≥3.10 with pandas, numpy and pyarrow, plus the UCSC utilities
`bedToBigBed`, `bedGraphToBigWig`, `bigBedInfo` and `hubCheck` on your `PATH`
(from [hgdownload](https://hgdownload.soe.ucsc.edu/admin/exe/)).

Build a hub from the bundled 1.4 Mb test slice, which takes a few seconds:

```bash
python -m vgptrack.cli build \
    --assembly GCA_000000000.1 \
    --sizes tests/data/test.chrom.sizes \
    --bed rm2=tests/data/rm2.bed.gz \
    --bed edta=tests/data/edta.bed.gz \
    --bed pantera=tests/data/pantera.bed.gz \
    --tool-version rm2=2.0.8 \
    --test-inputs \
    --out hub --description "test slice"
```

`--bed` inputs are fixtures and need `--test-inputs`, which marks the hub as a
test build. `--assembly` must have the form of a GenBank or RefSeq accession.

Expected output: `Core assembly, layout per-assembly, test build`,
`9,348 segments over 1,025,484 bp`, `hubCheck: clean`.

A production build reads a run table, one row per tool run on the assembly. The
fetch script downloads the inputs and writes the table:

```bash
A=GCA_951799975.1
python scripts/fetch_production_inputs.py \
    --assembly $A --tolid fGobNig1 \
    --sizes $A.chrom.sizes --alias $A.chromAlias.txt \
    --out production/$A

python -m vgptrack.cli build \
    --assembly $A \
    --sizes $A.chrom.sizes \
    --alias $A.chromAlias.txt \
    --runs production/$A/runs.tsv \
    --out hub --description "Gobius niger (black goby)"
```

`--alias` is needed on a real assembly because the tools name sequences after
different authorities.

The alias table of a UCSC hub does not always list both the GenBank and the
RefSeq name of a sequence. On 8 December 2026 the tables of the hubs
`GCA_015220805.1` and `GCA_036971445.1` had no `refseq` column, and the RM2
2.0.8 files of both species are filed under the RefSeq partners,
`GCF_015220805.1` and `GCF_036971445.1`. For such cases the fetch script uses
the partner that NCBI pairs with the assembly (`--partner` sets it by hand,
`--partner none` turns it off):

- It fetches a GenomeArk product filed under the partner's accession when none
  is filed under the assembly's. The row of `runs.tsv` then gives the partner
  in `run_accession`, with a `same_sequences` statement.
- When a BED holds names that `--sizes` and `--alias` do not know, the script
  reads the partner's alias table from UCSC GenArk (`--partner-alias` gives
  another file). It accepts a name only when a row of that table pairs it, in
  the `genbank` and `refseq` columns, with a name the assembly has. It never
  pairs names by position or by length, and it reads no other column.
- It writes the accepted names to `<out>/chromAlias.txt`, after the lines of
  `--alias`, and its log says so. Pass that file to `vgptrack build --alias`
  in place of the hub's table. The script writes no such file when
  `--sizes` and `--alias` resolve every name, and `vgptrack build` itself is
  unchanged.
- A run on the partner whose BED still holds an unknown name is left out of the
  run table.

The NGSEP file is named by ToLID (`--tolid`) and often holds sequences of
another accession beside those of the assembly. The script drops the rows on
those sequences and writes their names to
`<out>/ltrdenovo.dropped_sequences.tsv`. It uses the file only when every
chromosome of the assembly has at least one row, and leaves NGSEP out
otherwise. The chromosomes come from the NCBI sequence report of the assembly;
`--chromosomes` reads them from a local file. [docs/LTRDENOVO.md](docs/LTRDENOVO.md)
gives the rule in full.

The run table columns are `tool_id`, `bed`, `version`,
`run_accession`, `source_url`, `source_checksum`, `converter` and
`same_sequences`. A tool with no row is counted as not run.

Adding a tool takes a row in `config/tools.tsv`, a converter in `scripts/` and
an entry in the fetch script.

### Viewing in IGV

```bash
python -m vgptrack.cli session --hub hub/GCA_951799975.1 --out igv_session.xml
```

writes an IGV session plus a genome descriptor that streams the reference from
UCSC GenArk, so there is nothing to download. See [docs/TESTING.md](docs/TESTING.md).
The session writer still lists the track names used before the Core and
Complete summaries; it has not been updated.

### Build stamp

The build records, in every assembly directory, which code built it. It writes the
commit hash, the build date, the layout, the vocabulary version and the
checksum of each input to `build_info.json`. The documentation page of the
tracks shows the same in a "Build" section, with one line to quote when
reporting a problem, for example:

```
GCA_951799975.1, built 2026-12-03 02:10 UTC, code fe94ee4a1b (hub-2026-12-03), production build, layout per-assembly, vocabulary dfam-rm-2026.1-draft
```

In the per-assembly layout the line is also a comment at the top of
`trackDb.txt`. A tag on the commit appears in brackets after the hash.

The build reads the commit from git. Where the code is installed without its
`.git` directory, set `VGPTRACK_COMMIT` to the installed commit. A test build
from a tree with uncommitted changes says so in its stamp.

### What the build refuses

A production build stops with an error when:

- a tool's version is below the `min_version` of `config/tools.tsv`
  (RepeatModeler2 below 2.0.8);
- a `source_url` is not under the repository that `config/tools.tsv` names for
  the tool (`config/production_sources.tsv` lists the prefixes);
- a `run_accession` is not the assembly and the row has no `same_sequences`
  statement;
- `--bed` or `--no-check` is given without `--test-inputs`;
- the code or config has uncommitted changes, or its commit cannot be read
  (see [Build stamp](#build-stamp)).

The build does not refuse an assembly that lacks a tool. If the missing tool is
`core_required`, the assembly gets a Partial summary. The tool has no track of
its own on that assembly, or a zero-item file in the uniform layout.

## Deposition tracker

The tracker is a web page that shows, for each assembly of the VGP freeze, which
repeat annotation products are on GenomeArk and which assembly accession each
one was run on: <https://clemgoub.github.io/VGP_TEbed/>. A GitHub Actions
workflow (`.github/workflows/tracker.yml`) rebuilds and publishes it every
Monday at 06:17 UTC. The date of the snapshot is at the top of the page.

The page has a Definitions tab with the status rules. The design choices and the
counts of the first snapshots are in [docs/TRACKER.md](docs/TRACKER.md).

### Reading the page

The switch at the top sets what a deposit is compared with. It has six
positions: five references, then a view without a reference. The page opens on
the first.

| Position | Reference accession |
|---|---|
| Publication table (default) | main-haplotype accession of the freeze table prepared for the publication |
| Shujun's table | `GenBank_ID` column of the spreadsheet "VGP TE benchmarking species" |
| Clement's table (freeze 1.3) | `Accession` column of `VGP_freeze1.3_04-20-26.csv` on GenomeArk |
| Version used by most tools | the version that the largest number of tools ran on |
| Served by UCSC | the version that the UCSC Genome Browser serves |
| none (colour by collection and version) | no reference and no status: the colour gives the collection of the name the file carries (GenBank, RefSeq, ToLID) and the shade gives the version |

Under a reference, a cell shows the status of the deposit against the reference
accession. An annotation is "usable" when every nuclear sequence of the
reference accession is the same record in the assembly the tool ran on. A
GenBank accession and a RefSeq accession with the same nuclear records are one
version, so either can be used. The "References" tab compares the five
references with each other.

The rows are the 579 assemblies of the freeze. Two species that only the
publication table has (fXipGla1, fPlaTei1) follow in a block of their own. They
are in no count of the page, and the tables mark them with `publication_only`
in the column `species_set`.

Without a reference, the page compares nothing. It shows where the files are,
and the "Version conflicts" tab explains how two versions of one assembly
differ when the tools are split between them.

The page also has these controls:

- A click on a coloured cell or on an assembly ID opens a panel with the
  evidence: accession, assembly comparison, file link, date. Escape closes it.
- A click on a column header sorts the grid. A second click reverses the order.
- The "libraries" and "legacy runs" boxes add columns. Legacy runs never count
  in the totals.
- The "Re-run lists by tool" tab lists, for one tool, the assemblies to run
  again and the accession to run on. That accession is the reference chosen
  with the switch, so the tab needs one of the five references.
- The tool-set boxes on the Overview decide which products the "complete"
  counts and filters refer to.
- The address keeps the tab and the switch position, so a view can be shared
  as a link, for example
  <https://clemgoub.github.io/VGP_TEbed/#mismatch;by_version>. The tab names are
  `overview`, `assemblies`, `mismatch`, `refs`, `rerun`, `changes` and `methods`;
  the switch positions are `publication`, `shujun`, `freeze_table`, `most_used`,
  `ucsc` and `by_version`. An address without a switch position opens on
  `publication`.

### Depositing data

The tracker recognises a deposit by its path in the bucket and reads the
assembly from the file name. Upload access to GenomeArk is not covered here.

**Which accession to run on.** The "Re-run lists by tool" tab and
`rerun_lists.tsv` give, for each tool and assembly, the accession to run on.
It is the reference chosen with the switch. `reference_accessions.tsv` lists
the accession of every reference for each assembly. A GenBank accession and
its RefSeq twin count as one version when their nuclear sequences are the same
records.

**Where the files go.** All paths are under `downstream_analyses/repeats/`.
The tracker sees a file only when its path matches one of the patterns below.
A file with another name or in another directory is not listed until a row is
added to `tracker/tracker_products.tsv` (see "Adding a tool or a product").

| Product | Path |
|---|---|
| RM2 2.0.8 .out | `systematic_annotations/RepeatModeler-v2.0.8/RepeatMasker/<accession>.fa.out` |
| RM2 library | `systematic_annotations/RepeatModeler-v2.0.8/fasta/<accession>-families.fa` |
| EDTA gff3 | `systematic_annotations/EDTA-v2.3.2/<accession>/<accession>.fa.mod.EDTA.TEanno.gff3` |
| EDTA library | `systematic_annotations/EDTA-v2.3.2/<accession>/<accession>.fa.mod.EDTA.TElib.fa` |
| Pantera .out | `panteraGA/<accession>/<accession>.<text>.panteraGA.fa.out.gz` |
| Pantera library | `panteraGA/<accession>/<accession>.<text>-pantera-pass.fa` or `.fa.gz` |
| FasTAN bed | `FasTAN/<accession>.fa.tan.1aln.bed` |
| NGSEP gff | `systematic_annotations/NGSEPLTRSv511/<ToLID>_NGSEPLTRS.gff` |
| NGSEP library | `systematic_annotations/NGSEPLTRSv511/<ToLID>_NGSEPLTRS_conservedTEs.fa` |
| FastLTR .out | `systematic_annotations/FastLTR-RepeatMasker/<accession>.fa.mod.out` |
| FastLTR library | `systematic_annotations/FastLTR/<directory>/<accession>/<name>.fasta` |
| LTR_retriever library | `systematic_annotations/LTR_retriever/<accession>/<accession>.fa.mod.LTRlib.fa` |

**Documenting the assembly version.**

- Write the full accession with its version in the file name:
  `GCA_009914755.4`, not `GCA_009914755`. The patterns do not match an
  accession without a version.
- Run the tool on the FASTA of that accession and keep its sequence names
  unchanged. For an annotation file named by accession, the tracker reads the
  first 64 kb, and the last 64 kb when the file is not compressed. It looks
  the sequence IDs up in the freeze assembly and its twin. GenBank and RefSeq
  IDs are both recognised.
- A new assembly version gets a new file under the new accession. Do not
  replace the content of a file and keep the old name.
- RM2 2.0.8 has one exception to running again. When every nuclear sequence
  record of the new version is unchanged, copy the three files to names that
  carry the new accession and add a row to `ported_runs.tsv` in the
  `RepeatModeler-v2.0.8` directory. The tracker then reports the accession the
  tools ran on, with the relation `ported`. When nuclear sequences changed,
  move the earlier files to `superseded_assembly_versions/` in that directory
  and run again. The tracker counts no file there as a deposit. See "Ported
  runs and superseded versions" in [docs/TRACKER.md](docs/TRACKER.md).
- A file named by ToLID carries no assembly version. The tracker reads such a
  file in full and compares its sequence IDs with the chromosomes of the
  reference. A chromosome without any call then looks the same as a chromosome
  that was not run, and the file is reported as "incomplete". A file named by
  accession is not read in full and cannot get that status.

**Documenting the tool version.**

- The tracker takes the tool version from the directory name
  (`RepeatModeler-v2.0.8`, `EDTA-v2.3.2`, `NGSEPLTRSv511`). A new tool version
  goes in a new directory, with a new row in `tracker/tracker_products.tsv`.
- Keep the header that the tool writes. The tracker reads the version from the
  header of EDTA gff3 files (`annotated by EDTA v…`) and reports it in the
  `header_version` column of `deposition_status.tsv`. On 30 November 2026,
  533 of 547 EDTA headers stated v2.3.1 in the directory named `EDTA-v2.3.2`.
  The tracker reads no version from the header of the other tools.

**After the deposit.** The page is rebuilt every Monday, or by hand (see
"Maintenance"). The "Deposits and changes" tab lists the files added since the
previous snapshot. The cell of the assembly shows the status of the new file,
and a click on it opens the evidence. A file that does not appear matched no
pattern.

### Tables

The page header links to the tables that the builder writes next to it. The
"Download" button on the Assemblies tab gives the current view as a TSV file.

| File | One row per |
|---|---|
| `deposition_status.tsv` | reference, assembly, product and deposit, with the status and the reason |
| `version_mismatches.tsv` | reference, assembly and accession other than the reference |
| `reference_accessions.tsv` | assembly, with the accession of each reference, a version label per reference, the UCSC state and the Cactus accession |
| `reference_versions.tsv` | assembly, with the freeze-table accession and the most used version compared, and the usable annotations per reference |
| `accession_versions.tsv` | assembly version that holds a deposit, with its tools and products |
| `version_conflicts.tsv` | pair of versions of one assembly, with an `explanation` column |
| `rerun_lists.tsv` | reference, tool and assembly whose deposit is missing or not usable, with the action and the target accession |
| `snapshot_listing.tsv` | object of the bucket listing (used for the change log of the next build) |

### Building it locally

```bash
python tracker/build_tracker.py --out site --cache .tracker-cache
npm install --no-save jsdom && node tracker/test_tracker_page.js site
```

The first command writes `site/index.html` and the tables. The second loads the
page in jsdom and compares its counts with the tables (43 checks, and one
more when a ported RM2 .out is deposited). To look at
the result, serve the folder and open <http://localhost:8000>:

```bash
python -m http.server 8000 --directory site
```

- The builder needs Python 3 and nothing outside the standard library. It does
  not import `vgptrack`.
- A first build takes about 20 minutes: the builder requests the sequence
  records of each assembly from NCBI (4 requests per second, no API key) and
  reads the NGSEP files in full. Later builds reuse `.tracker-cache`; one took
  11 seconds on a laptop.
- `--previous <older site>/snapshot_listing.tsv` fills the "Deposits and
  changes" tab with the files added, removed or modified since that snapshot.
- `--no-content-check` skips reading the annotation files. Files named by
  ToLID then cannot be assigned to an assembly version.
- The checks need a recent Node. Node 18 fails to load the current jsdom;
  Node 22 (the workflow's version) and Node 24 work.

### Adding a tool or a product

Add one row to `tracker/tracker_products.tsv`. The builder recognises a product
by matching `regex` against the object key under
`downstream_analyses/repeats/`.

| Column | Meaning |
|---|---|
| `product_id`, `short` | identifier and column label |
| `tool`, `tool_label`, `version` | products of one tool share `tool`; the version comes from the directory name |
| `kind` | `annotation` (has coordinates) or `library` |
| `tier` | `track` (genome annotations), `library`, or `legacy` (shown on request, never counted) |
| `id_type` | `acc` when the file name carries an accession, `tolid` when it carries a ToLID |
| `content` | `sample` reads the first and last 64 kb, `full` reads the whole file (needed for `tolid`), `none` reads nothing |
| `regex` | pattern with a named group `acc` or `tolid` |

### Maintenance

- **Run it by hand:** Actions > Repeat annotation tracker > Run workflow.
- **Schedule stops:** GitHub disables scheduled workflows after 60 days without
  repository activity. A manual run turns the schedule back on.
- **Slow run:** GitHub drops a workflow cache that was not used for 7 days, so a
  run can start from an empty cache and take about 20 minutes.
- **Freeze table:** the builder reads `VGP_freeze1.3_04-20-26.csv` from
  GenomeArk at each run. A new freeze file needs its name changed in
  `FREEZE_KEY` at the top of `tracker/build_tracker.py`.
- **Tables copied from spreadsheets:** the publication table and Shujun's
  table are read from `tracker/publication_table.tsv` and
  `tracker/shujun_table.tsv`, copies made on 7 December 2026. The builder does
  not read the spreadsheets. After a change to a spreadsheet, export the tab
  as CSV, run `python tracker/update_publication_table.py export.csv` or
  `python tracker/update_shujun_table.py export.csv`, and commit the file.
  The page shows the date of each copy.
- **UCSC lists:** the builder fetches the GenArk list and the list of native
  databases at each run. If UCSC does not answer, it uses the copy in
  `.tracker-cache`; the page shows the date of the list.
- **New reference:** add a row to `tracker/tracker_references.tsv`. A
  reference that comes from a table also needs that table in `tracker/`, with
  an `assembly_id` column and an accession column.
- **Not live:** the page is a snapshot. It cannot list the bucket itself when
  it is served outside GenomeArk.

## How it works

1. **Ingest** — each tool provides a standardized BED16
   ([INPUT_FORMAT.md](docs/INPUT_FORMAT.md)); coordinates
   validated against `chrom.sizes`, sequence names reconciled via chromAlias.
2. **Harmonize** — each tool's class label is mapped onto a shared hierarchy via
   `config/class_map.tsv` (AI-driven for prototype, pending Dfam-Repbase harmonisation). The tool's original label is always preserved.
3. **Segment** — per-base state, run-length encoded. Support counts **distinct
   tools**, carried as a bitmask, so one tool's overlapping calls cannot inflate
   it.
4. **Aggregate into elements** — boundary disagreement is absorbed into BED12
   thick/thin geometry rather than merged away.
5. **Plan the summaries** — the tiers of `config/tools.tsv` and the tools run
   on the assembly give a Core and a Complete summary, or a Partial one.
   `vgptrack/plan.py` lists every track, its file, its labels and its parent,
   and the writers and the checks read that list.
6. **Build tracks** — bigBed/bigWig via the UCSC utilities, validated with
   `hubCheck`.

Full detail in [docs/SPECIFICATION.md](docs/SPECIFICATION.md).

## Repository layout

```
vgptrack/          pipeline package
  ingest.py        BED16 reading, validation, class harmonization
  segment.py       per-base segmentation and agreement resolution
  summary.py       segment and element summary tracks, per lane
  plan.py          run table, tiers, Core/Complete/Partial rule, track plan
  hub.py           per-tool tracks, discordance track, hub files
  bigfiles.py      UCSC utility wrappers
  igvsession.py    IGV session/genome writers
  cli.py           command-line driver
config/            tool manifest and tiers, class vocabulary, summary lanes, display styles, production sources, colours  (data, not code)
docs/              input format (normative), specification, testing guide, design notes
tests/data/        1.4 Mb slice for a runnable end-to-end example
tests/             pytest suite for the summaries and their lanes (`python -m pytest tests`)
scripts/           tool-output → BED16 converters, production input fetcher
tracker/           GenomeArk deposition tracker: builder, product table, page template, page checks
report/, qc/       concordance figures and ingest QC from the goby run
```

`config/class_map.tsv` is **data, not code**. It carries a version header and a
provisional-status marker; re-running against a new version rebuilds every track
and nothing in the pipeline hardcodes a class name.

## Contributing

Most useful right now:

- **A curated truth set** for any vertebrate assembly, so the output can finally
  be benchmarked rather than merely described.
- **Vocabulary review** — `config/class_map.tsv` maps 135 observed labels onto a
  Wicker-style hierarchy. Mapping errors silently become false disagreement.
- **Converters** for new tools (`scripts/`). For supported tools the native
  output + converter is the preferred ingest — the converter extracts
  everything the native format offers and documents what cannot be carried.
  For tools without a converter, the
  [BED16 input format](docs/INPUT_FORMAT.md) is the interchange: supply that
  and the tool joins the build with no new code.
- **Design critique** — the open questions are collected in
  [docs/DESIGN_NOTES.md](docs/DESIGN_NOTES.md).

## AI usage disclosure

**Much of the code and documentation in this repository was written with an AI
assistant (Anthropic's Claude), working interactively with the maintainer.** We
disclose this for the same reason the development-status warning above exists:
you should know what you are looking at before you rely on it.

What that means concretely:

- **Design decisions are human.** What the tracks represent, how disagreement is
  encoded, what counts as support, and the decision not to merge tools into a
  single answer were specified by the maintainer.
- **Most implementation and prose were AI-drafted**, then reviewed, corrected
  and tested by the maintainer. Commits made by the assistant carry a
  `Co-authored-by:` trailer.
- **Verification does not depend on trusting either of us.** Every quantitative
  claim in the README and [SPECIFICATION.md](docs/SPECIFICATION.md) is derived
  from the built tracks, the bundled test slice reproduces its documented output
  exactly, and hubs are validated with UCSC `hubCheck`. Re-run the quickstart
  and check.
- **The known limitations are unchanged by this.** The output is not
  benchmarked, and no amount of code review substitutes for a curated truth set
  — see [Known limitations](docs/SPECIFICATION.md#9-known-limitations).

Treat AI-drafted code the way you would treat code from any unfamiliar
contributor: read it before depending on it, and report anything that looks
wrong. Bug reports are welcome and useful.

## Citing

Please **don't** cite this yet. There is nothing benchmarked to cite. If it is
useful in preparing work, link to this repository and state the commit.

## License

GPL-3.0. See [LICENSE](LICENSE).
