# Implementation brief: summary lanes v2 (segmented + element-merged, 3 lanes each)

Status: ready to implement. Written 2026-11-19 from the analysis project; the
implementer is Claude Code working in this repo. Reference cartoon:
`docs/summary_track_current_vs_target.png` (panel b = current code, panel c =
segmented target).

## 1. What changes, in one paragraph

The single pooled, element-merged `repeatSummary` track is replaced by **six
summary tracks**: two designs x three lanes. The lanes are **combined**, **TE
tools** and **tandem tools**. Design A (**segments**, new) emits a feature
wherever the set of the lane's supporting tools changes, labelled with the tool
count and coloured by class, lighter for fewer tools. Design B (**elements**, existing) is the current
`merge_for_display` -> `core_runs` -> `build_summary_bed` path, unchanged in
algorithm but run once per lane instead of once over all tools. Per-tool detail
tracks, the bigWig signals and `toolUnique` are out of scope and stay as they
are.

## 2. Decisions

Settled by the user:

| | Decision |
|---|---|
| S1 | Keep both designs; each is built as 3 lanes: combined, TE, tandem. |
| S2 | Segments: cut wherever the lane's supporting-tool set changes, even inside one locus (slide example 1\|4\|3\|2). Gaps stay empty. |
| S3 | Segment label = tool count. Colour = consensus class, as in the element tracks, lighter for fewer tools (changed on 2026-11-19 from a blue count ramp, so that the two designs share one colour per class). Nothing filtered: a 1-tool segment is drawn at the same height as a 4-tool one. |
| S4 | Click/hover reads `k of N eligible tools · agree to <depth>`, N = eligible tools of the lane. Disagreement is displayed, never resolved away. |
| S5 | WindowMasker is excluded from class-agreement counts (it already abstains: every WM row maps to bare `repeat`). |
| S6 | Per-tool detail tracks unchanged. |

Still open. Implement the **default** and make each switchable from config
(no code change needed to flip it later):

| | Question | Default | Evidence (black goby, `work/segments.parquet`) |
|---|---|---|---|
| D1 | Does WindowMasker count toward support in the combined lane? | **No.** WM stays as a per-tool track only. | Combined lane features: 12.27 M with WM vs 5.05 M without (x2.4). |
| D2 | RM2 / Pantera calls of Simple_repeat / Satellite: TE lane or tandem lane? | **Lane membership is by tool** (manifest scope). A general_homology tool's tandem-class call appears in the TE lane, with its class visible in `perToolClass`. | As built: 66,885 TE-lane segments (4.85 Mb, 1.10 % of the lane) carry a `TE vs tandem` conflict, in 36,414 elements. See section 10.1. Since 2026-11-22 a restricted tool's class outside its own scope no longer votes, which leaves 32,684 elements (section 10.2). |
| D3 | Segment boundaries: lane bitmask only, or also per-tool class changes? | **Bitmask plus class colour** (changed on 2026-11-20 from bitmask only, after the colour of segments became the class colour). Adjacent runs with the same lane mask and the same display colour are coalesced, and class variation inside is folded into attributes (rules in section 5.3). | Class splits add +15.3 % (combined, no WM), +17.7 % (TE), 0 % (tandem). As built, colour cuts add +6.7 % (combined), +7.9 % (TE), 0 % (tandem). |
| D4 | Slivers of 20 bp or less in the segment design? | **Kept**, which is the point of the design. `--sliver` applies to the element design only. | 41 % of combined (no WM) and TE segments are 20 bp or less. As built: 42.5 % (combined), 41.8 % (TE), 26.8 % (tandem). |

Feature counts per lane, estimated before implementation (bitmask-only
segmentation, goby, 10-tool build of 2026-08-26). The pooled element track of
that build has 3,478,259 features. The first build of the lanes code gave
the same counts as the "mask only" column; the counts of the current default
(mask plus colour) are in section 10.1.

| lane | tools | bp (Mb) | segments (mask only) | segments (mask + class) | median len (bp) |
|---|---|---|---|---|---|
| combined, no WM (default) | 9 | 472.6 | 5,045,621 | 5,816,280 | 32 |
| combined, all 10 | 10 | 514.4 | 12,271,109 | 13,029,816 | 21 |
| TE | 6 | 440.0 | 4,460,869 | 5,249,344 | 35 |
| tandem | 3 | 101.2 | 461,020 | 461,020 | 40 |

## 3. Lane configuration (new file `config/lanes.tsv`)

The file is tab-separated. The block below is aligned with spaces so it can be
read here; do not copy it as is, because `long_label` contains spaces.

```
lane_id   short_label        long_label                                         tools
combined  Repeat support     All tools (WindowMasker excluded): support per tool-set segment   rm2,edta,pantera,fastltr,fastan,ltrdenovo,satellome,trf,repet
te        TE tool support    TE tools: support per tool-set segment             rm2,edta,pantera,fastltr,ltrdenovo,repet
tandem    Tandem support     Tandem tools: support per tool-set segment         fastan,satellome,trf
```

* Tools listed but not run on an assembly are dropped from that lane for that
  build (`ran` is decided by `--bed`, as now). A lane with no ran tools is still
  written as an empty bigBed, because contribTracks requires identical
  filenames across assembly directories.
* D1 is flipped by adding `windowmasker` to the combined row; D2 by moving tools
  between rows. Validate at load: every tool_id exists in `tools.tsv`. Write the
  ran tools that belong to no lane to the build log as an information line,
  not a warning: WindowMasker is in no lane under the D1 default, so a warning
  would appear on every default build.
* Add `--lanes` to `vgptrack build` (default `config/lanes.tsv`).

## 4. Pipeline (`vgptrack/cli.py::build`)

Keep the existing all-tool segmentation: it feeds `segments.parquet`, the
bigWig signals, the divergence heat track and `toolUnique`. Then, per lane:

```python
lane_tools = ran.subset(lane.tools & set(ran.ids))       # subset PRESERVES bits
seg_l = segment.segment_all(hits[hits.tool_id.isin(lane_tools.ids)],
                            lane_tools, reg, sizes,
                            conflict_depth_threshold=args.conflict_threshold)
seg_l = segment.add_eligibility(seg_l, lane_tools, reg)
seg_l.to_parquet(f"{work}/segments_{lane}.parquet")
# design A
bedA = summary.build_segment_bed(seg_l, lane, lane_tools, reg, palette)
# design B (existing code, per lane)
elem = summary.merge_for_display(seg_l, sliver_bp=args.sliver)
ts, te = summary.core_runs(seg_l, elem)
bedB = summary.build_summary_bed(elem, lane_tools, reg, palette, thick=(ts, te))
```

Why re-segment per lane rather than project the combined segmentation:
`mean_div` is pooled across tools at segmentation time (`div_sum/div_n` are not
stored per tool), so a projected lane would report divergence contaminated by
tools outside the lane. Agreement and eligibility must also be lane-pure.
Re-segmentation guarantees both. (The hits frame carries `tool_id`, set in
`ingest.py:140`; `segment_sequence` already filters on it per tool at
`segment.py:155`, so filtering hits is an optimisation, not a requirement.)

Cost: three extra `segment_all` passes. Run them sequentially and free each
lane's frame after writing, to bound peak RAM (the all-tool parquet alone
loads at about 3 GB RSS). Report wall time per lane in the build log. If the
total build time becomes a problem, raise it rather than switching to
projection silently.

`core_runs` has its own `sliver_bp` argument (default 20), and the current
call at `cli.py:99` does not pass `--sliver` to it. The snippet above copies
that call. Pass `sliver_bp=args.sliver` in the per-lane call unless the user
says the fixed 20 bp is intended.

`summary.set_tool_bits` is module-global; set it per lane or pass bits
explicitly, so a lane's `supportingTools` can only name that lane's tools.

## 5. Design A: segment bigBed

### 5.1 Output files and names

| file | track name |
|---|---|
| `repeatSegCombined.bb` | `repeatSegCombined` |
| `repeatSegTE.bb` | `repeatSegTE` |
| `repeatSegTandem.bb` | `repeatSegTandem` |

### 5.2 Format: `bigBed 9 +` (new autoSql `SEGMENT_AS` in `summary.py`)

| field | value |
|---|---|
| chrom, chromStart, chromEnd | the coalesced segment (section 5.3) |
| name | `str(nSupport)`, e.g. `3`. This is the on-screen label. |
| score | `round(1000 * nSupport / n_lane_tools_ran)` |
| strand | `.` |
| thickStart, thickEnd | chromStart, chromEnd (always full height: S3) |
| itemRgb | class colour shaded by absolute count (section 5.4) |
| nSupport | popcount of the lane mask |
| nEligible | from `add_eligibility` on the lane (already unions the observed mask, so nSupport <= nEligible) |
| supportingTools | lane tools present, comma-separated, in manifest order |
| perToolClass | `tool:class` for each supporting tool (distinct classes joined with `/` when folded, see 5.3) |
| consensusClass | consensus path |
| agreement | depth name (`LEVEL_NAMES`) |
| conflict | level of first disagreement, or `none` |
| meanDivergence | length-weighted over the coalesced run, or `not reported` |
| mouseOver | section 5.5 |

### 5.3 Coalescing rule (D3 default)

After `segment_all` (whose `_encode_runs` also splits on class, vote and
evidence changes), merge **adjacent** rows (same chrom, end == next start)
whose lane `mask` and display colour (class colour of the consensus, or the
conflict colour) are identical. Nothing else is a merge key. Inside a
coalesced run:

* `agree_depth` = minimum over sub-runs; `conflict_depth` = shallowest
  conflict present (the same "honest summary" rule as `merge_for_display`).
* `consensus_path` truncated to `agree_depth`.
* `perToolClass` lists each tool's distinct classes in genomic order.
* `nEligible` = length-weighted mode (as in `merge_for_display`).
* `mean_div` = length-weighted mean of non-NaN sub-runs.

Implemented as `summary.coalesce_by_mask`, with three modes exposed as
`--segment-split {mask+colour,mask,mask+class}`: `mask+colour` is the default
above, `mask` merges on the lane mask alone (the first D3 default), and
`mask+class` keeps every row of `seg_l`.

### 5.4 Colour

The hue is the consensus class colour from `config/palette.tsv`, the same as
in the element tracks. It is mixed with white by tool count, and the same
count has the same shade in every lane. `shade` is the share of the class
colour kept:

| nSupport | 1 | 2 | 3 | 4 | 5 | 6+ |
|---|---|---|---|---|---|---|
| shade | 0.30 | 0.45 | 0.60 | 0.75 | 0.88 | 1.00 |

A conflict at class level or above is drawn in the conflict colour (black),
unshaded: black at shade 0.45 would be the grey of an unclassified repeat.
The shades are in `config/support_ramp.tsv`. The hub documentation page shows
them as a legend, one row per class.

The first version of this brief used a single ColorBrewer Blues ramp by count,
with no class colour.

### 5.5 mouseOver

One line, fields in this order:

```
{k} of {N} eligible {lane-noun} tools · {agreement clause} | {perToolClass} | div {x}%
```

* lane-noun: `TE` / `tandem` / empty for combined.
* agreement clause:
  * 2 or more classifiers, no conflict -> `agree to {depth}`
  * conflict -> `disagree at {level}` (for example `disagree at TE vs tandem`)
  * exactly 1 classifier -> `single classification ({tool}: {class})`
  * 0 classifiers -> `unclassified`
  * a tool whose class vote `resolve_agreement` leaves out is not a
    classifier here. A vote is left out when the locus is outside the tool's
    scope, or when the class the tool asserts is (section 10.2). The clause
    names the tool at the end: `; not counted, outside scope: {tools}`. Its
    class stays in `perToolClass`.
* Examples from the cartoon:
  * `3 of 4 eligible TE tools · agree to superfamily | rm2:LTR/Gypsy, pantera:LTR/Gypsy, edta:LTR/Gypsy`
  * `3 of 5 eligible tools · agree to superfamily; not counted, outside scope: fastan | rm2:LTR/Gypsy, pantera:LTR/Gypsy, fastan:tandem`
  * `2 of 2 eligible TE tools · disagree at TE vs tandem | rm2:tandem/simple, pantera:LTR/Gypsy`
    (two homology tools; not part of the cartoon)
  * `1 of 3 eligible TE tools · single classification (pantera: DNA/hAT) | pantera:DNA/hAT`

## 6. Design B: element bigBeds per lane

| file | track name |
|---|---|
| `repeatElemCombined.bb` | `repeatElemCombined` |
| `repeatElemTE.bb` | `repeatElemTE` |
| `repeatElemTandem.bb` | `repeatElemTandem` |

Two rules of the element algorithm changed on 2026-11-20, after the tracks
were viewed on UCSC (see "Element conflict rules" in `docs/DESIGN_NOTES.md`):
runs merge only within one of three conflict states, and absorbed slivers no
longer decide an element's conflict. The rest is as described here.

Same `SUMMARY_AS` and the same code path as today, fed `seg_l` and
`lane_tools`. Two expected behaviour changes, which are improvements and not
regressions:

* The artificial `TE vs tandem` conflict elements disappear from the tandem
  lane, where no tool emits a TE class. In the TE lane most of them probably
  disappear, but under the D2 default some can remain: an rm2 or pantera call
  of Simple_repeat / Satellite stays in the TE lane and can overlap a TE call
  from another TE-lane tool. This is inferred from the lane definitions and
  has not been measured. Count the `TE vs tandem` elements per lane in the
  acceptance run (section 10). They remain in the combined lane, which is by
  design.
* The flag `only {ne} of {n_ran} tools can call this class` must use the
  lane's ran-tool count, not the global one. `build_summary_bed` already
  computes `n_ran` from its `tools` argument (`summary.py:452`), so passing
  `lane_tools` gives the lane count without a code change. Assert it in the
  tests.

`repeatSummary.bb` is retired. Update every reference (line numbers are those
of the working tree, including the staged changes listed in section 12):

* `vgptrack/cli.py:104-121` (autoSql file, BED, bigBed and the `basesCovered`
  check; the per-lane loop of section 4 replaces this block)
* `vgptrack/summary.py:1` (module docstring) and `:37` (`table repeatSummary`
  in `SUMMARY_AS`; the three element tracks share this autoSql, so rename the
  table, for example to `repeatElements`)
* `vgptrack/bigfiles.py:4` (docstring)
* `vgptrack/hub.py:100-102`
* `vgptrack/igvsession.py:24`
* `scripts/hubspace_upload.sh:56` (probe URL)
* `README.md:52`
* `docs/SPECIFICATION.md:36,216`

## 7. Hub (`hub.py::write_trackdb`, `write_docs`; `igvsession.py`)

Under the existing `repeatConsensus` superTrack, replace `track repeatSummary`
with two composites:

```
track repeatSegments          compositeTrack on, type bigBed 9 +
    shortLabel Repeat support segments
    longLabel  One feature per change of supporting-tool set; label = tool count
    subtracks: repeatSegCombined (pack), repeatSegTE (hide), repeatSegTandem (hide)
    itemRgb on; mouseOverField mouseOver; searchIndex name is NOT useful here (name = count), so drop extra_index for these
track repeatElements          compositeTrack on, type bigBed 12 +
    shortLabel Repeat elements (merged)
    longLabel  Compact view: adjacent compatible segments merged into elements; thick = all eligible tools agree
    subtracks: repeatElemCombined (dense), repeatElemTE (hide), repeatElemTandem (hide)
```

Default visibility: segments combined `pack`, element combined `dense`, the
four scope lanes `hide`. As built since 2026-11-24, all six lane tracks are
switched on and open in `dense`, as do the two support signals; the per-tool
tracks open in `squish` (section 10.3). The IGV session shows all six lanes
as well. Keep the `bed_to_bigbed(..., extra_index=["name"])`
call for the element tracks only. Update the IGV session to the same six
tracks with the same default visibility. Update the generated
`documentation.html` (via `write_docs`): one section per design, the colour
ramp legend, the lane definitions copied from `lanes.tsv`, and the D1-D4
settings used for this build.

## 8. Checks (fail the build, like the existing `basesCovered` check)

For every lane:

1. bigBed `basesCovered` (segments) == `basesCovered` (elements) == covered bp
   of `seg_l`.
2. Segments: no two adjacent features (end == next start, same chrom) share
   the same `supportingTools` and the same colour. In mask mode, no two share
   the same `supportingTools`.
3. `1 <= nSupport <= nEligible`, and `nSupport == len(supportingTools)`.
4. `supportingTools` contains only the lane's tools; WindowMasker never
   appears in a lane that excludes it.
5. Union of TE and tandem lane coverage <= combined lane coverage (equality
   when D2 = by tool and every ran tool is in a scope lane).

## 9. Tests (new `tests/test_lanes.py`, pytest)

pytest is not installed in the current environment (`import pytest` fails),
and `tests/` holds only `data/`. Install pytest before writing the tests.

**Cartoon fixture.** Units are 100 bp; one chrom `chrT` of 10,000 bp. Tools
ran: rm2, pantera, edta, ltrdenovo, fastan. Hits:

| tool | start | end | class |
|---|---|---|---|
| rm2 | 500 | 4500 | LTR/Gypsy |
| pantera | 1000 | 4500 | LTR/Gypsy |
| pantera | 6000 | 7200 | DNA/hAT |
| edta | 1000 | 3800 | LTR/Gypsy |
| ltrdenovo | 1000 | 3000 | LTR (order only) |
| fastan | 4200 | 5000 | Satellite |

Expected:

| track | features (start-end:count) |
|---|---|
| repeatSegTE | 500-1000:1, 1000-3000:4, 3000-3800:3, 3800-4500:2, 6000-7200:1 |
| repeatSegTandem | 4200-5000:1 |
| repeatSegCombined | 500-1000:1, 1000-3000:4, 3000-3800:3, 3800-4200:2, 4200-4500:3, 4500-5000:1, 6000-7200:1 |
| repeatElemCombined | 3 elements: 500-4500 (thick 1000-3000), 4500-5000 (empty core), 6000-7200 (empty core) |
| repeatElemTE | 2 elements: 500-4500 (thick 1000-3000), 6000-7200 (empty core) |
| repeatElemTandem | 1 element: 4200-5000 |

Plus hover strings: 3000-3800 in TE = `3 of 4 eligible TE tools · agree to
superfamily`; 4200-4500 in combined starts `3 of 5 eligible tools · agree to
superfamily; not counted, outside scope: fastan`; 6000-7200 in TE starts
`1 of 3 eligible TE tools`.

The combined-lane expectations above were corrected on 2026-11-19 after
running the fixture through the code. The first version of this brief, and
panel c of the cartoon, expected a `TE vs tandem` conflict at 4200-4500 and
four combined elements. The code records no conflict there: fastan is a
tandem-scope tool, rm2 and pantera place the locus outside its scope, and
`resolve_agreement` leaves its class vote out (see "Scope-gated
classification votes" in `docs/DESIGN_NOTES.md`). The user chose to keep the
gating and change the expectation. The cartoon image has not been redrawn.

**Regression.** Run `simulate.py` scenarios (`jitter`, `unique`,
`classconflict`, `tandem`, `ltronly`) through the build with the default
lanes and assert the section 8 checks.

## 10. Real-data acceptance (black goby, GCA_951799975.1)

Rebuild with all 10 inputs, then report back to the analysis project:

* features, bigBed size (MB) and build wall time per track;
* the section 8 checks passing;
* the number of `TE vs tandem` conflict elements in each element lane
  (section 6);
* feature counts compared with the section 2 table (combined about 5.05 M,
  TE about 4.46 M, tandem about 0.46 M in mask mode);
* a browser smoke test in IGV (session) and on hubSpace: load time at a
  10 kb and a 1 Mb window for `repeatSegCombined`.

If `repeatSegCombined.bb` makes 1 Mb windows unusable, raise it. The
candidate fix is a coarser zoom summary or a `maxWindowToDraw`, not merging:
merging is design B's job.

### 10.1 Results (builds of 2026-11-19 and 2026-11-22)

All 10 inputs, default lanes, `--segment-split mask+colour`, `--sliver 20`,
and the element conflict rules of 2026-11-20. The tracks were rebuilt on
2026-11-22 from the lane segmentations of the full build of 2026-11-19
(`work-lanes/segments_<lane>.parquet`). Every section 8 check passed and
hubCheck reported no errors.

| | combined | TE | tandem |
|---|---|---|---|
| tools | 9 | 6 | 3 |
| covered bp | 472,607,000 | 440,041,590 | 101,233,535 |
| segments | 5,383,362 | 4,814,187 | 461,020 |
| segments of 20 bp or less | 2,286,715 | 2,013,386 | 123,386 |
| segments drawn as class conflict | 911,421 (95.7 Mb) | 758,247 (93.1 Mb) | 0 |
| `repeatSeg*.bb` size (MB) | 197 | 174 | 10 |
| elements | 2,175,295 | 2,118,765 | 257,940 |
| elements drawn as class conflict | 381,884 (96.7 Mb) | 378,922 (94.2 Mb) | 0 |
| `TE vs tandem` elements | 36,106 | 36,414 | 0 |
| `repeatElem*.bb` size (MB) | 233 | 222 | 17 |

The union of the TE and tandem lanes covers 472,607,000 bp, the same count
as the combined lane (`check_lane_nesting`).

Before the changes of 2026-11-20 the same data gave 5,045,621 / 4,460,869 /
461,020 segments (mask only), 2,110,425 / 2,053,815 / 257,940 elements, and
49,543 / 47,996 / 0 `TE vs tandem` elements. In the combined lane, 141.3 Mb
were then in elements drawn as class conflicts.

`TE vs tandem` in the TE lane (D2). The 66,885 conflicted segments cover
4.85 Mb. In those segments EDTA asserts a tandem class over 2.50 Mb
(`repeat:tandem:simple`), Pantera over 1.74 Mb (`repeat:tandem:simple`) and
RepeatModeler2 over 0.48 Mb. fastan, satellome and trf are not members of
the TE lane, so they cast no votes there. EDTA is declared `structural_te`,
and its note in `config/tools.tsv` says its simple-repeat calls "fall
outside scope and are excluded from classification". The gate compares the
tool's scope with the class of the locus, not with the class the tool
asserts, so those calls do vote where the homology tools call a TE.

Time and memory of the full build of 2026-11-19 (laptop, one process):
2,214 s wall, 18.7 GB peak resident memory. Per lane: combined 836 s, TE
689 s, tandem 67 s. Rebuilding the six tracks from the saved lane
segmentations took 1,244 s.

Browser smoke test. The user loaded the hub on genome.ucsc.edu from hubSpace
and the tracks drew correctly. Two loci the user found there led to the
changes of 2026-11-20. Cold reads of `repeatSegCombined.bb` from hubSpace
with `bigBedToBed` took 2.6 s for a 10 kb window (24 features) and 2.6 s for
a 1 Mb window (4,937 features), measured on the mask-only build. Nobody has
measured the drawing time in the browser at 1 Mb or opened the IGV session.

### 10.2 Scope gate on the asserted class (build of 2026-11-22)

Section 10.1 records that EDTA's simple-repeat calls voted where the
homology tools call a TE. Two changes followed.

1. `resolve_agreement` drops the class vote of a restricted tool
   (`structural_te`, `ltr_only`, `tandem`) when the class it asserts is
   outside its own scope. The tool still counts toward support, and its
   class stays in `perToolClass`. Homology tools are unrestricted, so D2 is
   unchanged for them: a Pantera simple-repeat call against a RepeatModeler2
   TE call is still a `TE vs tandem` conflict.
2. `resolve_agreement` writes the tools whose vote it counted to a
   `class_mask` column, and both track designs read it. Before, each design
   worked the counted votes out again. The element design did so without
   the scope gate: fastan over 100 bp of an LTR element that one TE tool
   calls made the element read `Repeat (unclassified) 2/2 ... agree to
   repeat` while its segments read `single classification (rm2: LTR/Gypsy)`.
   In the element tracks a vote that was left out is marked
   `(outside scope)` in `perToolClass`.

Full build of 2026-11-22 against the tracks of section 10.1
(`work-lanes/staging/compare_scope_gate.tsv`). Every section 8 check passed
and hubCheck reported no errors. Counts are track features. The counts of
the tandem lane did not change.

| | combined before | combined after | TE before | TE after |
|---|---|---|---|---|
| segments | 5,383,362 | 5,383,090 | 4,814,187 | 4,813,947 |
| `TE vs tandem` segments | 78,199 (5.26 Mb) | 66,793 (2.69 Mb) | 63,690 (5.54 Mb) | 54,719 (2.85 Mb) |
| segments drawn as class conflict | 911,421 (95.7 Mb) | 902,434 (94.3 Mb) | 758,247 (93.1 Mb) | 751,522 (91.7 Mb) |
| unclassified segments, no conflict | 793,919 (40.93 Mb) | 793,878 (40.93 Mb) | 827,985 (49.64 Mb) | 827,938 (49.63 Mb) |
| segments naming a tool as not counted | 370,236 (32.0 Mb) | 586,903 (56.5 Mb) | 86,487 (7.5 Mb) | 104,754 (14.4 Mb) |
| elements | 2,175,295 | 2,173,679 | 2,118,765 | 2,115,452 |
| `TE vs tandem` elements | 36,106 (8.24 Mb) | 32,562 (5.98 Mb) | 36,414 (8.21 Mb) | 32,684 (5.98 Mb) |
| elements drawn as class conflict | 381,884 (96.7 Mb) | 379,780 (95.4 Mb) | 378,922 (94.2 Mb) | 376,301 (92.8 Mb) |
| unclassified elements, no conflict | 273,076 (45.3 Mb) | 225,653 (32.9 Mb) | 230,928 (31.9 Mb) | 219,306 (28.9 Mb) |
| elements with an `(outside scope)` vote | not marked | 208,992 | not marked | 41,941 |

The `TE vs tandem` segment figures of section 10.1 (66,885 segments,
4.85 Mb in the TE lane) were counted on the rows of the lane segmentation.
The figures here are counted on track features, where a merged run takes
the shallowest conflict of its rows, so the two sets do not match.

Outside the lanes: `toolUnique` kept its 3,531,245 features, and the mean of
`repeatSupportFrac.bw` moved from 0.572753 to 0.573386. The build took
1,763 s and 18.6 GB peak resident memory.

Not measured: how much of each difference comes from change 1 and how much
from change 2. The rise in segments naming a tool as not counted includes
both. Before, a tool left out by the gate was still listed as counted when
its class matched the consensus or when the segment held a conflict.

The saved lane segmentations of earlier builds have no `class_mask` column,
and the track builders refuse them.

### 10.3 Short class conflicts, default display, tool colours (2026-11-24)

The three changes below leave the element, signal and per-tool files
unchanged. We rebuilt the segment tracks from the lane segmentations of the
10.2 build (`work-lanes2/staging/rebuild_segments.log`).

1. Short class conflicts. A class conflict of 20 bp or less that the
   element track absorbs into the element on its left is drawn, in the
   segment track, in the colour of the segment it is attached to. The
   segment keeps its boundaries, its `conflict` field and its hover. In
   `mask+colour` mode the track is also cut between an absorbed conflict and
   one that stays black.
2. Default display. The lane tracks and the two support signals open in
   `dense`, the per-tool tracks in `squish`.
3. Tool colours. The browser draws every feature of a per-tool track in
   the tool's colour, and the hover gives `canonicalClass | name`.
   `--tool-track-colour class` restores the class colours.

| | combined before | combined after | TE before | TE after |
|---|---|---|---|---|
| segments | 5,383,090 | 5,405,691 | 4,813,947 | 4,836,937 |
| segments with a class conflict | 902,434 (94.32 Mb) | 925,035 (94.32 Mb) | 751,522 (91.74 Mb) | 774,512 (91.74 Mb) |
| of these, absorbed and drawn in a class colour | 0 | 158,815 (1.04 Mb) | 0 | 146,263 (0.95 Mb) |
| black segments | 902,434 (94.32 Mb) | 766,220 (93.27 Mb) | 751,522 (91.74 Mb) | 628,249 (90.79 Mb) |
| black segment bases outside a black element | 1,044,157 | 0 | 951,427 | 0 |

The segment counts rise by 22,601 and 22,990 because of the new cut. After
the change 201,408 black segments of 20 bp or less remain in the combined
lane and 153,887 in the TE lane; each lies inside a black element. The
tandem lane has no class conflict, and its file is byte-identical to the one
of the 10.2 build. The last row comes from
`work-lanes2/staging/check_black.py`, run on the segment tracks before and
after against the element tracks of the 10.2 build.

Not measured: how the tracks draw in the browser with the new defaults, and
whether the dense display shows the per-segment hover.

## 11. Documentation

* `docs/SPECIFICATION.md` section 3 ("The unit of display: the element"):
  rewrite as two units, the **segment** (primary, evidence view) and the
  **element** (compact view), with the lane model and the D1-D4 settings.
  Update the file table (line 36) and the track schema (line 216 onward) for
  six files. Line 36 currently says `bigBed 12+11` and line 216 says
  `bigBed 12+12`; take the extra-field count from `SUMMARY_AS` and use it in
  both places.
* `README.md` track table.
* `docs/DESIGN_NOTES.md`: one entry recording why both designs exist.

## 12. Repo hygiene

* Work on a branch (`summary-lanes`). The working tree currently has staged
  changes to `vgptrack/cli.py`, `vgptrack/hub.py` and
  `scripts/hubspace_upload.sh`, plus unstaged changes to `config/class_map.tsv`,
  `docs/REPORT.md` and `report/`. These are not part of this brief. Commit or
  stash them with the user's agreement first; do not fold them into this
  change.
* Do not reorder `config/tools.tsv`: row order is the bitmask.

## 13. Out of scope

Per-tool tracks, bigWig signals, `toolUnique`, divergence heat, ingestion of
Pantera / FastLTR `.out` from GenomeArk, Dfam/Repbase classification
homogenisation, and multi-species builds.
