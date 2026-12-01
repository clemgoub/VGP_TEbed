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
> - Only **one assembly** has been processed end to end, with **three of four**
>   intended tools.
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

A UCSC-style assembly track hub (also loadable in IGV) containing:

| Track | What it shows |
|---|---|
| **repeatSeg\<Lane\>** | one feature per change of the supporting-tool set, labelled with the number of tools and coloured by class, lighter where fewer tools agree; hovering gives each tool's class and how deeply they agree |
| **repeatElem\<Lane\>** | compact view: adjacent compatible segments merged into one feature per element, with thick/thin geometry showing where the tools agree on boundaries |
| **repeatSupport**, **repeatSupportFrac** | per-base signals at full resolution, not display-merged |
| **repeatDivergenceHeat** | divergence from the family consensus, RepeatMasker-style shading (dark = 0%, light = 40%+); the quantitative `repeatDivergence.bw` is still built and drives the IGV heatmap |
| **toolUnique** | intervals called by exactly one tool — where the tools disagree most |
| **repeat_\<tool\>** | each tool's full unmodified output, with its own class label preserved verbatim |

Both summary tracks are built for three lanes (`config/lanes.tsv`): all tools
except WindowMasker, the TE tools, and the tandem tools. The counts in a lane
use only that lane's tools.

![The hub on the UCSC Genome Browser](report/ucsc_hub_view.png)

*The hub as served to the UCSC Genome Browser, 49 kb of black goby chr15
(`OX637609.1`). Top to bottom: **Repeat Summary** (consensus class by colour,
thick block = the core every eligible tool agreed on, thin = full extent);
**Tool Support** and **Support Fraction** per-base signals; **Divergence**
rendered RepeatMasker-style (dark = 0%, light = 40%+); **Single-tool Calls**
marking where exactly one tool made the call; then all ten per-tool tracks with
each tool's unmodified output. The disagreement is displayed, not resolved.
This screenshot predates the summary lanes: its top track is the former single
Repeat Summary track, which the segment and element tracks replace.*

## Status

Processed end to end on one assembly: `GCA_951799975.1` (*Gobius niger*, black
goby), with nine tools: RepeatModeler2, EDTA, Pantera, FasTAN, fastLTR,
LTRDeNovo, Satellome, and — pulled straight from the assembly's public GenArk
track set — TRF (simpleRepeat) and WindowMasker (WM + SDust). The GenArk pair
are the first inputs rebuildable for any VGP assembly with no local files
(see [docs/GENARK_TRACKS.md](docs/GENARK_TRACKS.md)).

Four of the six inputs are rebuildable from public GenomeArk data — see
[docs/FASTLTR.md](docs/FASTLTR.md) and [docs/EDTA.md](docs/EDTA.md) for the S3
keys and the converters. Two are supplied locally for now: Pantera, because
GenomeArk publishes its TE *library* (196 consensus sequences) but not the
RepeatMasker annotation ([docs/PANTERA.md](docs/PANTERA.md)); and LTRDeNovo,
which is not on GenomeArk at all ([docs/LTRDENOVO.md](docs/LTRDENOVO.md)).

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
| LTRDeNovo | 5.7 Mb | 0.15 Mb |

Adding tools in that order, the union saturates: 409.0 → 428.8 → 431.3 → 463.8
→ 463.9 → 464.0 Mb. Only FasTAN adds substantial new territory (+32.5 Mb),
because it is the only tandem-repeat specialist in the set. Pantera adds just
2.2 Mb of its own but has the lowest pairwise Jaccard among the three homology
tools (0.542 against RepeatModeler2, 0.526 against EDTA), so it contributes the
most independent *support* per bp.

The two LTR specialists behave very differently. fastLTR adds almost no
territory but 98.1% of what it calls falls on loci the summary independently
classifies as LTR — corroboration rather than extension. LTRDeNovo overlaps
fastLTR at a Jaccard of only 0.102 (73.4% of its bp are not called by fastLTR
at all), yet just 37.3% of its territory is classified LTR by the consensus.
That figure splits sharply by detection method — 85.4% for its 228 structural
calls, 13.7% for its 2,876 homology calls — which is documented in
[docs/LTRDENOVO.md](docs/LTRDENOVO.md) and is worth understanding before
treating an LTRDeNovo homology call as an LTR annotation.

Support is broadly distributed: 110 Mb rests on a single tool, 135 Mb on two,
185 Mb on three, 32 Mb on four, 1.6 Mb on five, and 0.01 Mb on all six.

These numbers describe **what the tools said**, not what is true. See
[Known limitations](docs/SPECIFICATION.md#9-known-limitations).

## Quickstart

Requires Python ≥3.10 with pandas and numpy, plus the UCSC utilities
`bedToBigBed`, `bedGraphToBigWig`, `bigBedInfo` and `hubCheck` on your `PATH`
(from [hgdownload](https://hgdownload.soe.ucsc.edu/admin/exe/)).

Build a hub from the bundled 1.4 Mb test slice — takes about a second:

```bash
python -m vgptrack.cli build \
    --assembly TESTASM \
    --sizes tests/data/test.chrom.sizes \
    --bed rm2=tests/data/rm2.bed.gz \
    --bed edta=tests/data/edta.bed.gz \
    --bed pantera=tests/data/pantera.bed.gz \
    --allow-missing \
    --out hub --description "test slice"
```

`--allow-missing` is needed because the slice predates fastLTR and FasTAN: the
manifest records `ran=yes` for them, and the build refuses by default to ship a
documented tool as an empty track. See [Guard against a forgotten
input](#guard-against-a-forgotten-input).

Expected output: `9,348 segments over 1,025,484 bp`, `4,048 display features`,
`hubCheck clean`.

On a real assembly, add `--alias` (tools use different sequence-naming
authorities, so this is effectively required) and `--twobit`:

```bash
python -m vgptrack.cli build \
    --assembly GCA_951799975.1 \
    --sizes GCA_951799975.1.chrom.sizes \
    --alias GCA_951799975.1.chromAlias.txt \
    --bed rm2=rm2.bed --bed edta=edta.bed --bed pantera=pantera.bed \
    --out hub --description "Gobius niger (black goby)" \
    --twobit https://hgdownload.soe.ucsc.edu/hubs/GCA/951/799/975/GCA_951799975.1/GCA_951799975.1.2bit
```

Adding a tool is a `--bed` argument plus a row in `config/tools.tsv`. Tools in
the manifest without a `--bed` become empty placeholder tracks automatically.

### Viewing in IGV

```bash
python -m vgptrack.cli session --hub hub/GCA_951799975.1 --out igv_session.xml
```

writes an IGV session plus a genome descriptor that streams the reference from
UCSC GenArk, so there is nothing to download. See [docs/TESTING.md](docs/TESTING.md).

### Guard against a forgotten input

If `config/tools.tsv` records `ran=yes` for a tool but no `--bed` is given for
it, `build` aborts:

```
error: config/tools.tsv records ran=yes for ['pantera'], but no --bed was given,
       so they would ship as empty tracks and reduce the repeatSupport ceiling.
```

A tool omitted from the command line otherwise ships as a valid, empty,
zero-feature bigBed — the hub builds, `hubCheck` passes, and the only symptom is
a `repeatSupport` ceiling one lower than it should be. That is easy to miss, and
[was missed once](docs/PANTERA.md#history). Resolve it by supplying the input,
setting `ran=no` in the manifest if the tool genuinely has no coordinates for
this assembly, or passing `--allow-missing` to build anyway (which downgrades
the error to a warning).

## Deposition tracker

The tracker is a web page that shows, for each assembly of the VGP freeze, which
repeat annotation products are on GenomeArk and which assembly accession each
one was run on: <https://clemgoub.github.io/VGP_TEbed/>. A GitHub Actions
workflow (`.github/workflows/tracker.yml`) rebuilds and publishes it every
Monday at 06:17 UTC. The date of the snapshot is at the top of the page.

The page has a Definitions tab with the status rules. The design choices and the
counts of the first snapshots are in [docs/TRACKER.md](docs/TRACKER.md).

### Reading the page

The switch at the top sets what a deposit is compared with. It has three
positions:

| Position | Rows | What a cell shows |
|---|---|---|
| accession in the freeze table | one per freeze assembly | status of the deposit against the accession in the freeze table |
| version used by most tools | one per freeze assembly | the same status against the version that most tools ran on |
| none (colour by collection and version) | one per freeze assembly | no status: the colour gives the collection of the name the file carries (GenBank, RefSeq, ToLID) and the shade gives the version |

Under the first two positions, an annotation is "usable" when every nuclear
sequence of the reference accession is the same record in the assembly the tool
ran on. Under the third, the page compares nothing with a reference. It shows
where the files are, and the "Version conflicts" tab explains how two versions
of one assembly differ when the tools are split between them.

The page also has these controls:

- A click on a coloured cell or on an assembly ID opens a panel with the
  evidence: accession, assembly comparison, file link, date. Escape closes it.
- A click on a column header sorts the grid. A second click reverses the order.
- The "libraries" and "legacy runs" boxes add columns. Legacy runs never count
  in the totals.
- The tool-set boxes on the Overview decide which products the "complete"
  counts and filters refer to.
- The address keeps the tab and the switch position, so a view can be shared
  as a link, for example
  <https://clemgoub.github.io/VGP_TEbed/#mismatch;by_version>. The tab names are
  `overview`, `assemblies`, `mismatch`, `changes` and `methods`; the switch
  positions are `most_used` and `by_version`.

### Tables

The page header links to the tables that the builder writes next to it. The
"Download" button on the Assemblies tab gives the current view as a TSV file.

| File | One row per |
|---|---|
| `deposition_status.tsv` | reference, assembly, product and deposit, with the status and the reason |
| `version_mismatches.tsv` | reference, assembly and accession other than the reference |
| `reference_versions.tsv` | assembly, with the freeze-table accession and the most used version |
| `accession_versions.tsv` | assembly version that holds a deposit, with its tools and products |
| `version_conflicts.tsv` | pair of versions of one assembly, with an `explanation` column |
| `snapshot_listing.tsv` | object of the bucket listing (used for the change log of the next build) |

### Building it locally

```bash
python tracker/build_tracker.py --out site --cache .tracker-cache
npm install --no-save jsdom && node tracker/test_tracker_page.js site
```

The first command writes `site/index.html` and the tables. The second loads the
page in jsdom and compares its counts with the tables (27 checks). To look at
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
5. **Build tracks** — bigBed/bigWig via the UCSC utilities, validated with
   `hubCheck`.

Full detail in [docs/SPECIFICATION.md](docs/SPECIFICATION.md).

## Repository layout

```
vgptrack/          pipeline package
  ingest.py        BED16 reading, validation, class harmonization
  segment.py       per-base segmentation and agreement resolution
  summary.py       segment and element summary tracks, per lane
  hub.py           per-tool tracks, discordance track, hub files
  bigfiles.py      UCSC utility wrappers
  igvsession.py    IGV session/genome writers
  cli.py           command-line driver
config/            tool manifest, class vocabulary, summary lanes, colours  (data, not code)
docs/              input format (normative), specification, testing guide, design notes
tests/data/        1.4 Mb slice for a runnable end-to-end example
tests/             pytest suite for the summary lanes (`python -m pytest tests`)
scripts/           tool-output → BED16 converters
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
