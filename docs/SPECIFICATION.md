# VGP Multi-Tool Repeat Track Hub — Format Specification

**Status:** prototype, validated end-to-end on `GCA_951799975.1` (*Gobius niger*, black goby).
**Vocabulary version:** `dfam-rm-2026.1-draft` (provisional).
**Validation:** `hubCheck` clean, full track validation.

---

## 1. What this hub is

Repeat annotation from several independent tools, published as **evidence rather
than as a verdict**. Nothing is filtered on the basis of agreement; a locus called
by one tool alone is displayed as prominently as one called by all. Where tools
disagree — about presence, about extent, or about classification — the
disagreement is encoded in the display rather than resolved away.

This is deliberately *not* a merged annotation. A merge requires deciding whose
boundary and whose classification wins, and that decision is exactly what the
official pipeline is being built to make. Until then, the honest product is the
evidence.

---

## 2. Directory layout

Per the UCSC contributed-tracks layout:

```
hub.txt
genomes.txt
groups.txt
documentation.html
GCA_951799975.1/
    trackDb.txt
    documentation.html
    repeatSegCombined.bb      bigBed 9+9    segments, combined lane
    repeatSegTE.bb            bigBed 9+9    segments, TE lane
    repeatSegTandem.bb        bigBed 9+9    segments, tandem lane
    repeatElemCombined.bb     bigBed 12+12  merged elements, combined lane
    repeatElemTE.bb           bigBed 12+12  merged elements, TE lane
    repeatElemTandem.bb       bigBed 12+12  merged elements, tandem lane
    repeatSupport.bw          bigWig
    repeatSupportFrac.bw      bigWig
    repeatDivergence.bw       bigWig
    repeatDivergenceHeat.bb   bigBed 9
    toolUnique.bb             bigBed 9+4
    repeat_rm2.bb             bigBed 9+7
    repeat_edta.bb            bigBed 9+7
    repeat_pantera.bb         bigBed 9+7
    repeat_fastltr.bb         bigBed 9+7  (empty — did not run)
```

**Two rules govern this layout and both have consequences in the code:**

1. **Filenames are identical in every assembly directory.** One `trackDb.txt`
   serves all assemblies, so it cannot reference an assembly and cannot reference
   a file that might be missing. A tool that did not run therefore gets an
   **empty but schema-valid bigBed**, not a missing file. `repeat_fastltr.bb`
   above is such a file: 0 features, full 18-field schema, opens correctly.
2. **Binary formats only.** No BED, no GFF, no gzip. Everything is bigBed or
   bigWig, built with the UCSC utilities and indexed for name search.

`genomes.txt` is **appended** to, never overwritten — building a second assembly
must not erase the first.

---

## 3. The units of display: segments and elements

The pipeline computes per-base state, then run-length encodes it into
**segments**: maximal runs of bases with identical tool support, identical
per-tool class and identical evidence type.

The summary is drawn from these segments in two ways, the **segment** tracks
and the **element** tracks. Both are built once per **lane**.

### Lanes

A lane is a named subset of the tools, defined in `config/lanes.tsv`. The
default table has three:

| Lane | Tools | Tracks |
|---|---|---|
| combined | every tool except WindowMasker | `repeatSegCombined`, `repeatElemCombined` |
| TE | rm2, edta, pantera, fastltr, ltrdenovo, repet | `repeatSegTE`, `repeatElemTE` |
| tandem | fastan, satellome, trf | `repeatSegTandem`, `repeatElemTandem` |

Each lane is segmented again from the hits of its own tools. Its support
count, eligible count, agreement and mean divergence therefore come from those
tools alone. Projecting the all-tool segmentation onto a lane would not give
this, because mean divergence is averaged across tools when the segments are
built.

A tool listed in a lane that did not run on an assembly is dropped from the
lane for that build. A lane with no tool that ran still gets its two files,
empty (rule 1 of section 2).

The lanes have four settings. Each has a default and can be changed without
editing code:

| Setting | Default | How to change it |
|---|---|---|
| Does WindowMasker count in the combined lane? | No. It keeps its per-tool track and still counts in the `repeatSupport` signals and in `toolUnique`. | Add `windowmasker` to the combined row of `lanes.tsv`. |
| Where do RepeatModeler2 and Pantera calls of simple repeats and satellites go? | A tool belongs to a lane as a whole, so these calls stay in the TE lane. Where one overlaps a TE call from another TE-lane tool, the TE lane reports a `TE vs tandem` disagreement. | Move tool ids between rows of `lanes.tsv`. |
| Where do segment tracks cut? | Where the set of supporting tools changes, and where the class colour changes. | `--segment-split mask` cuts on the tool set alone; `--segment-split mask+class` also cuts wherever one tool's class changes. |
| Are segments of 20 bp or less kept? | Kept in the segment tracks. Absorbed in the element tracks. A class conflict that short, absorbed by the element track, is drawn in its neighbour's colour in the segment track. | `--sliver` sets the threshold for both. |

### The segment: the evidence view

A segment feature starts wherever the lane's set of supporting tools changes,
even inside one repeat, and wherever the class colour changes. A segment
therefore has one tool set and one colour. A locus covered by one, then four, then three, then
two tools is drawn as four features labelled `1`, `4`, `3`, `2`. Bases that no
tool of the lane calls are left empty.

The label is the number of supporting tools. The colour is the consensus
class colour of the element tracks (`config/palette.tsv`), mixed with white
according to the same number: lighter for fewer tools, the full class colour
from six tools up (`config/support_ramp.tsv`). A conflict at class level or
above is black at every count, as in the element tracks. The same count has the
same shade in every lane. Nothing is filtered: a one-tool segment is drawn at
the same height as a four-tool one, and segments of a few bases are kept,
because they are where two tools place a boundary differently.

A class conflict of 20 bp or less that touches the segment before it is not
black. It is drawn in that segment's colour, shaded by its own tool count. The element track absorbs such a conflict into the
neighbouring element (section "The element" below), so before this rule the
segment track showed black where the element track showed a class colour. At
`OX637609.1:15,074,656-15,074,658` RepeatModeler2's Tc1/Mariner call starts
2 bp before EDTA's SINE call ends. The segment stays a feature
of its own. Its `conflict` field and its hover still state the disagreement,
and the hover adds `over 2 bp (coloured as the adjoining segment)`. A short
conflict with no segment before it stays black in both designs. With the
default cut, a black segment always lies inside a black element.

`segment_all` also cuts where a tool's class, vote or evidence changes. In the
default `mask+colour` mode most of those cuts are removed: adjacent runs with
the same tool set and the same display colour are joined. A change from one
LTR superfamily to another does not cut, because both are the LTR colour; a
change from LINE to LTR does. The joined run takes these values:

| Value | Rule inside a joined run |
|---|---|
| agreement depth | shallowest of the sub-runs, lowered to the depth of the classification the sub-runs share |
| conflict | shallowest conflict present |
| consensus class | the shared classification, cut to the agreement depth |
| eligible tools | length-weighted mode |
| mean divergence | length-weighted mean of the sub-runs that have a value |
| per-tool class | each tool's distinct classes in genomic order, joined with ` > ` |

In `mask` mode runs are joined on the tool set alone, and a joined run is
coloured by the classification its sub-runs share. That hides a class
covering a few bases inside a longer run: at `OX637609.1:15,019,044` four
bases of LINE consensus were joined to 345 bases of disputed ClassI and drawn
grey, while the element track drew the same four bases green. Cutting on
colour is the default for that reason.

### The element: the compact view

The **element** is a maximal run of adjacent covered bases whose consensus
classification stays compatible and whose conflict state does not change.
Segments that differ only in *which* tools cover them are merged, and that
boundary disagreement is re-expressed as BED12 geometry:

| Geometry | Meaning |
|---|---|
| **Thick block** | longest contiguous run where *every eligible tool* called it |
| **Thin extent** | union of all tool calls at this locus |
| **Entirely thin** | no position in the element has full eligible support |

Two guards keep elements honest:

- **Sliver absorption (≤20 bp).** A segment shorter than this never starts a
  new element. Without this, single-base boundary jitter splits one repeat
  into three features. A sliver is **not** transparent, though: it inherits
  the class and conflict state of the nearest non-sliver to its left, and
  boundaries are evaluated on those effective values. A sliver therefore
  joins the element to its left, but cannot bridge a genuine class change —
  the old unconditional rule let a 7 bp fragment fuse two multi-tool tandem
  runs into a mostly single-tool TE element spanning 1 kb.
- **Conflict state must match to merge.** Class compatibility alone over-fuses:
  a truncated consensus path is a prefix of a longer one, so a conflicted stretch
  would absorb a clean neighbouring element and poison its classification.
  There are three states: no conflict, conflict below class level, and conflict
  at class level or above (the one drawn black). A stretch where tools dispute
  Class I against Class II therefore does not merge with a neighbour where
  they only differ on superfamily.
- **Slivers do not decide an element's conflict.** The element takes the
  shallowest conflict among its runs longer than the sliver threshold. A few
  bases of class conflict at a boundary stay visible in the segment track and
  do not turn the whole element black. An element made only of slivers uses
  all of its runs.

Before these two rules, the element at `OX637609.1:14,998,063-14,998,395` was
drawn black for 332 bp, although four tools call its 151 bp core DNA/TIR and
only its flank is disputed at class level.

Apart from the two conflict rules above, the element algorithm is the one
the former single `repeatSummary` track used. It now runs once per lane on
that lane's tools.

### Build-time checks

The CLI aborts if any of these fails, for any lane:

1. The segment bigBed, the element bigBed and the lane segmentation cover the
   same number of bases (`basesCovered`). No bases are lost or invented by
   joining or merging.
2. No two adjacent segment features have the same supporting tools and the
   same colour (`mask+colour` mode), or the same supporting tools (`mask`
   mode).
3. `1 <= nSupport <= nEligible`, and `nSupport` equals the number of tools in
   `supportingTools`.
4. `supportingTools` names only tools of the lane.
5. Lanes whose tools all belong to another lane cover no more bases than it.
   With the default table, the TE and tandem lanes together cover exactly the
   combined lane.

Full per-base resolution remains available in the bigWig signals, which are
built from the all-tool segmentation and are not merged.

---

## 4. Support: what "how many tools" means

**Support counts distinct tools, never calls.** Support is carried as a bitmask
with one bit per tool, so two overlapping calls from one tool set the same bit
and contribute 1. This is structural, not a rule applied afterwards — it cannot
be bypassed by a tool that emits redundant or nested annotations.

**The denominator is the eligible tool count, not the tool count.** A structural
LTR finder that cannot detect SINEs is not counted as dissenting at a SINE. For
each locus, `nEligible` is the number of tools whose declared detection scope
covers the consensus class.

Two corrections were needed here and both are in the code:

- *Observed evidence overrides declared scope.* If a tool declared out-of-scope
  for a class nonetheless emits calls there, it joins the denominator — otherwise
  support could exceed 100%. An assertion enforces `nSupport ≤ nEligible`.
- *Tools that did not run are excluded entirely* from both numerator and
  denominator, and from the "restricted denominator" flag.

---

## 5. Classification agreement: a depth, not a boolean

Tools classify at different resolutions. Measured on the real data:

| Tool | resolves to superfamily | stops at class | abstains |
|---|---|---|---|
| EDTA | 78% | — | — |
| RepeatModeler2 | 40% | — | 39% (`Unknown`) |
| Pantera | 8.6% | 62% | — |

A Pantera call of `DNA` alongside an RM2 call of `DNA/hAT-Ac` is **agreement at
class level**, not disagreement. Scoring it as disagreement would make Pantera
look like it contradicts everything.

Agreement is therefore reported as a **depth** on the hierarchy:

```
1 repeat  2 TE/non-TE  3 class  4 order  5 superfamily
```

- `agreeDepth` — deepest level at which all informative votes coincide.
- `conflictDepth` — shallowest level at which any two votes diverge; `-1` if none.
- **Abstention** (`Unknown`, `unclassified`, `NA`) neither deepens agreement nor
  creates conflict. A tool that declines to classify is not a dissenting vote.
- **Corroboration: with ≥2 informative voters, consensus deepens only while ≥2
  of them still reach that depth.** A coarse vote does not *conflict* with a
  finer one (see abstention), but neither does it *endorse* the finer levels:
  EDTA `ClassII:Helitron` + Pantera `ClassII` is consensus `ClassII`
  (`agree to class`), not `Helitron` — the superfamily is EDTA's alone and is
  visible in `perToolClass`, not promoted into the element's name and colour.
  A lone informative voter still resolves to its own full path: sole assertion
  is then the only evidence, and the display already labels it
  (`sole assertion at <depth>`, `nClassify=1`).
- **Agreement is capped at the first conflict.** A feature cannot claim
  superfamily consensus and class-level conflict simultaneously; the consensus
  path is truncated to match.

`Class disputed` and `Repeat (unclassified)` are **different labels**: the first
means every tool classified and they contradict each other; the second means
nobody ventured a class.

### Only assert what the tool asserted

Agreement depth is only meaningful if every vote is a claim the tool actually
made. A converter that fills in a plausible subclass the tool never reported
does not add information — it manufactures a vote, and that vote is then scored
as agreement or conflict against tools that genuinely classified. The result is
a confident-looking consensus resting on an inference the pipeline made about
itself.

This is why abstention is a first-class value in this design (`repeat`, class id
0) rather than something to be filled in. **A converter should abstain wherever
its tool abstains.**

The live case is FasTAN. It detects tandem arrays but does not classify them as
satellite vs simple vs low-complexity, so `scripts/fastan2bed.py` emits the
generic label `tandem` by default. The conventional size cut (period ≤ 6 →
`Simple_repeat`, > 6 → `Satellite`) is real and widely used, but it is *our*
inference, not FasTAN's call, so it is available only behind
`--classify-period`.

> **If you enable `--classify-period`,** the summary track reports class
> agreement between FasTAN and RepeatModeler2 at a subclass FasTAN never
> asserted. Measured on the three-chromosome slice, over segments whose
> boundaries are identical in both builds: **7.84 Mb of synthetic agreement**
> (inferred subclass happens to match, scored as consensus) and **1.25 Mb of
> synthetic conflict** (it happens to differ, scored as an inter-tool dispute).
> Mean `agreeDepth` moves 3.135 → 3.207. Nothing downstream can detect this,
> because by that point the inference is indistinguishable from a tool's own
> call. Use the flag only if you want the size-based split in the browser and
> accept that the agreement depth is then partly synthetic.

### Self-conflict

A single tool overlapping itself with incompatible classifications is graded by
the depth of the disagreement, not treated as a binary. Overlap is first
classified as *nested*, *library-redundant*, or *self-contradictory*; only
self-contradiction at or below the configured depth (default 3, order level)
downweights that tool's **classification vote**. It never affects that tool's
**repeat call** — the tool still saw a repeat there.

---

## 6. Track reference

**Default display.** The six lane tracks, the two support signals, the
divergence heat and the single-tool calls open in `dense`. The per-tool
tracks open in `squish`. All six lane tracks are switched on.

### repeatSeg\<Lane\>.bb — `bigBed 9+9`

One file per lane: `repeatSegCombined.bb`, `repeatSegTE.bb`,
`repeatSegTandem.bb`. `name` is the number of supporting tools, `score` is
that number as a fraction of the lane's tools that ran (x1000), `itemRgb` is
the class colour shaded by that number, and thickStart/thickEnd equal chromStart/chromEnd. Beyond
BED9:

| Field | Type | Meaning |
|---|---|---|
| `nSupport` | int | distinct tools of the lane calling a repeat here |
| `nEligible` | int | tools of the lane capable of calling this class |
| `supportingTools` | string | which ones, in manifest order |
| `perToolClass` | string | `tool:class` for each supporting tool |
| `consensusClass` | string | harmonized class at the agreed depth |
| `agreement` | string | depth name (`superfamily`, `class`, …) |
| `conflict` | string | depth name or `none` |
| `meanDivergence` | string | length-weighted, over tools reporting one |
| `mouseOver` | string | composed hover line |

`mouseOverField mouseOver`, `itemRgb on`. The files are not indexed on `name`,
because the name is a count.

The hover reads `{k} of {N} eligible {TE|tandem} tools · {agreement} |
{perToolClass} | div {x}%`. The agreement part is one of:

| Case | Text |
|---|---|
| two or more tools classify, no conflict | `agree to {depth}` |
| tools conflict | `disagree at {level}` |
| one tool classifies | `single classification ({tool}: {class})` |
| no tool classifies | `unclassified` |

A tool can assert a class that does not enter the agreement, for one of two
reasons. The locus lies outside its declared scope: FasTAN calling `tandem`
where the homology tools agree on an LTR element. Or the class it asserts
lies outside its declared scope: EDTA, declared `structural_te`, calling a
simple repeat. The hover names such a tool after
`not counted, outside scope:`, and its class still appears in
`perToolClass`. The segmentation records the counted votes in the
`class_mask` column of `work/segments_<lane>.parquet`, and both track
designs read them from there.

### repeatElem\<Lane\>.bb — `bigBed 12+12`

One file per lane: `repeatElemCombined.bb`, `repeatElemTE.bb`,
`repeatElemTandem.bb`. Every count below is over the lane's tools.

Standard BED12 plus:

| Field | Type | Meaning |
|---|---|---|
| `consensusClass` | string | harmonized class at the agreed depth |
| `nSupport` | int | distinct tools calling a repeat here |
| `nEligible` | int | tools capable of calling this class |
| `nClassify` | int | tools asserting a class beyond bare `repeat` |
| `supportingTools` | string | which ones |
| `agreement` | string | depth name (`superfamily`, `class`, …) |
| `conflict` | string | depth name or `none` |
| `perToolClass` | string | each tool's deepest statement in this element; `(outside scope)` marks a class vote that was left out, `(advisory)` one the tool itself contradicts or flags |
| `meanDivergence` | string | length-weighted, over tools reporting one |
| `evidence` | string | `homology`, or `structural + homology` |
| `flags` | string | plain-language caveats |
| `mouseOver` | string | composed hover line |

Indexed on `name` (`searchIndex`, `extraIndex`), `mouseOverField mouseOver`,
`itemRgb on`.

**The `name` field reads `{class} {nClassify}/{nSupport}`** — the numerator is
tools that asserted a class (anything deeper than bare `repeat`), the
denominator tools that detected the repeat at all. An earlier version showed
`nSupport/nEligible`, under which `DNA 3/3` could mean one tool said DNA and
two said Unknown — the natural reading of the label was false. A classification
backed by one tool out of three detectors now reads `DNA 1/3`, and the hover
names the classifier (`classified by edta only`) and downgrades `agree to
superfamily` to `sole assertion at superfamily`: agreement claims require at
least two classifying tools. Existence support is unchanged and lives in
`nSupport`/`nEligible` and the `repeatSupport` signal track.

The hover answers, in order: **what it is → how many tools out of how many could
→ how deeply they agree → what conflicts → core size → divergence.**

Each tool in the supporting list is annotated with its coverage of the element
when below 95% — `(edta,windowmasker 21%)` — because "supports" in a merged
element means "overlaps somewhere", not "spans": a tool present as a few
slivers and a tool covering end-to-end would otherwise read identically.
`nSupport` is the maximum per-base support anywhere in the element; the
`score`/`repeatSupportFrac` signal carries the length-weighted value (an
element with one tool over 79% of its bases and two over the rest scores
~0.30, not 0.5).

### Signals — `bigWig`, full per-base resolution

`repeatSupport` (1–3, mean 2.23) · `repeatSupportFrac` (0.33–1.0) ·
`repeatDivergence` (0–59.2%, mean 12.2%).

The two support signals render as bar charts. `repeatDivergence` renders as a
**heatmap with inverted saturation** — full colour at 0% divergence fading to
white at the 40% view limit, rather than the other way round. Divergence is a
proxy for insertion age, so this makes recent, potentially active insertions
the visually dense ones and lets ancient relics recede; a bar chart gave the
opposite emphasis, since the tallest bars were the oldest copies.

On UCSC the same convention ships as `repeatDivergenceHeat.bb` (bigBed 9,
`itemRgb`, drawn dense): grey level ramps linearly from black at 0%
divergence to light grey at the 40% ceiling, the classic RepeatMasker-track
shading. UCSC's bigWig renderer has no per-base heatmap mode, so the heat
view is a separate itemRgb track; adjacent segments with the same grey are
merged, the item name carries the divergence (mouseover), and the
quantitative signal remains in `repeatDivergence.bw`. IGV's heatmap
renderer has no alpha channel, so the fade is a ramp to white rather than to
transparency. This is a session-level display choice only: the underlying
bigWig is unchanged, and UCSC has no heatmap renderer for wiggle-type tracks,
so the hub's `trackDb.txt` keeps the standard bar rendering.

### toolUnique.bb — `bigBed 9+4`

Intervals called by **exactly one** tool: 1.52 M features, 91.1 Mb. Built from
**segments**, not elements — an element carries the maximum support seen anywhere
within it, so building from elements lost 43% of genuinely single-tool bases.

The mouseover names the tools that were **capable** of calling that class and did
not, which is a stronger statement than a tool that could never have seen it.

### repeat_<tool>.bb — `bigBed 9+7`

Full unmodified per-tool output. **`rawClass` preserves the tool's own label
verbatim**, beside the harmonized `canonicalClass`. Also carries `hitId`,
`divergence`, `consensusRange`, `evidence` (homology vs structural), and
`overlapStatus` in plain language.

The browser draws every feature of a per-tool track in the tool's colour
from `config/tools.tsv`. The track label has the same colour. The file
still stores the class colour in `itemRgb`, and `--tool-track-colour class`
makes the browser use it. Each stanza sets the hover with
`mouseOver $canonicalClass | $name`: the harmonised class, then the family
name as the tool reports it.

---

## 7. Class vocabulary

`config/class_map.tsv` is **data, not code**. It carries a version header, a
provisional-status marker, per-rule confidence, and a reserved `canonical_v2`
column for the forthcoming unified Dfam/Repbase classification. Re-running the
pipeline against a new map version rebuilds every track; nothing in the code
hardcodes a class name.

Coverage on the real data: **100% of 135 distinct observed labels**.

Design points worth knowing:

- **Uncertainty is first class.** A trailing `?` (RepeatMasker convention) means
  *best guess*, distinct from both a confident call and `Unknown`. The class is
  kept, confidence is demoted, and the vote is treated as advisory.
- **Lookup prefers rule specificity over candidate order.** `MITE/DTT` resolves
  through `DTT` → `Tc1Mariner`, not through `MITE*` → bare `TIR`. Getting this
  wrong discards superfamily information across a large fraction of EDTA's
  Class II calls.
- Colours are capped at 8 (UCSC guidance): colour carries **class**, geometry
  and hover carry everything finer.

---

## 8. Reproducing

```bash
python -m vgptrack.cli build \
    --assembly GCA_951799975.1 \
    --sizes   GCA_951799975.1.chrom.sizes \
    --alias   GCA_951799975.1.chromAlias.txt \
    --bed rm2=rm2.bed --bed edta=edta.bed --bed pantera=pantera.bed \
    --out hub --description "Gobius niger (black goby)" \
    --twobit https://hgdownload.soe.ucsc.edu/hubs/GCA/951/799/975/GCA_951799975.1/GCA_951799975.1.2bit
```

Swapping in real output from another tool is a `--bed` argument plus a row in
`config/tools.tsv`. Tools in the manifest without a `--bed` become empty
placeholders automatically. The build asserts the bp invariant and runs
`hubCheck` before exiting.

**Chromosome naming.** Tools lead with different naming authorities (INSDC vs
UCSC vs assembly-internal), so `--alias` is effectively required; without it,
sequence names that do not match `chrom.sizes` are dropped at ingest and reported
in the QC table.

---

## 9. Known limitations

- **Support measures agreement, not correctness.** Tools sharing a library or an
  algorithmic lineage are not independent evidence. RM2 and EDTA share
  RepeatMasker machinery, which inflates their pairwise agreement (J = 0.70)
  relative to either against Pantera (J ≈ 0.53).
- **Divergence is not comparable between tools** — each reports its own estimate
  against its own consensus. The aggregate `repeatDivergence.bw` averages only
  tools whose divergence *is* consensus-based (`Tool.divergence_is_consensus`);
  a tool measuring a different quantity is excluded from the mean and shows its
  value, self-labelled, on its own per-tool track. FasTAN is the current case:
  its figure is unit-to-unit divergence within an array, not age-proxy
  divergence from a library.
- **Classification depth can be inflated by converter flags.** `agreeDepth`
  assumes every vote is a claim the tool made. `fastan2bed.py
  --classify-period` breaks that assumption by inferring satellite/simple from
  period size, producing agreement at a subclass FasTAN never asserted. It is
  off by default; see §5, "Only assert what the tool asserted".
- **Discovery has not saturated.** One tool finds 320 Mb on average, two find
  401 Mb, three find 431 Mb. The curve is still climbing. Adding FasTAN as a
  fourth tool bore this out: on the three-chromosome slice it contributed
  7.07 Mb that no TE tool called, and more than tripled the tandem-classified
  fraction (3.19 → 11.03 Mb).
- **Boundaries rarely agree**: only 32–39% of calls have a start within 10 bp of
  the nearest start in another tool (median offset 50–64 bp). This is why the
  thick/thin geometry exists.
- **The vocabulary is provisional** and will be revised on the unified
  Dfam/Repbase release.
- **fastLTR has not been run** on this assembly; its track is an empty
  placeholder and it is absent from all denominators.
