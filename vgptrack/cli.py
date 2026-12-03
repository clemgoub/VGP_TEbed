"""End-to-end driver: per-tool BED16 inputs -> validated UCSC hub directory.

    python -m vgptrack.cli build \
        --assembly GCA_951799975.1 \
        --sizes data/GCA_951799975.1.chrom.sizes \
        --alias data/GCA_951799975.1.chromAlias.txt \
        --runs production/GCA_951799975.1/runs.tsv \
        --out hub

The run table (--runs) has one row per tool run on the assembly: its BED16,
its version and the URL of the production file it was converted from. A tool
of config/tools.tsv with no row did not run. The table decides the summaries
of the assembly (Core and Complete, Core alone, or Partial; vgptrack/plan.py).

--layout sets how the hub directory is laid out. `per-assembly` (default)
writes only the tracks an assembly has. `uniform` writes the same file names
and the same trackDb.txt in every assembly directory, with a zero-item file
where a track has no data.

Fixture inputs are given with --bed TOOL=PATH and --test-inputs. Such a build
is marked as a test build.
"""
from __future__ import annotations

import argparse
import dataclasses
import hashlib
import os
import sys
import time

import numpy as np
import pandas as pd

from . import (__version__, bigfiles, buildinfo, hub, ingest, plan, segment,
               summary, vocab)


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _write_bigbed(df: pd.DataFrame, name: str, as_text, standard: int,
                  args, outdir: str, extra_index=None) -> int:
    """Write *df* as <outdir>/<name>.bb and return the bases it covers.

    An empty table gives a bigBed with zero items. *as_text* None writes a
    plain BED of *standard* fields.
    """
    bed_path = os.path.join(args.work, f"{name}.bed")
    if len(df):
        df.sort_values(["chrom", "chromStart"], kind="stable").to_csv(
            bed_path, sep="\t", header=False, index=False)
    else:
        open(bed_path, "w").close()
    out_bb = os.path.join(outdir, f"{name}.bb")
    if as_text is None:
        bigfiles.bed_to_bigbed(bed_path, args.sizes, out_bb,
                               bed_type=f"bed{standard}")
    else:
        as_path = os.path.join(args.work, f"{name}.as")
        with open(as_path, "w") as fh:
            fh.write(as_text)
        bigfiles.bed_to_bigbed(bed_path, args.sizes, out_bb, as_file=as_path,
                               bed_type=bigfiles.bed_type_from_as(as_text, standard),
                               extra_index=extra_index)
    info = bigfiles.bigfile_info(out_bb)
    return int(str(info.get("basesCovered", "0")).replace(",", ""))


def _merge_equal(df: pd.DataFrame) -> pd.DataFrame:
    """Merge adjacent bedGraph rows of equal value. No base changes value."""
    if not len(df):
        return df
    c, s = df.chrom.to_numpy(), df.chromStart.to_numpy()
    e, v = df.chromEnd.to_numpy(), df.value.to_numpy()
    new = np.ones(len(df), dtype=bool)
    new[1:] = ~((c[1:] == c[:-1]) & (s[1:] == e[:-1]) & (v[1:] == v[:-1]))
    first = np.flatnonzero(new)
    last = np.r_[first[1:] - 1, len(df) - 1]
    return pd.DataFrame({"chrom": c[first], "chromStart": s[first],
                         "chromEnd": e[last], "value": v[first]})


def _write_bigwig(df: pd.DataFrame, name: str, args, outdir: str) -> None:
    bg = os.path.join(args.work, f"{name}.bedGraph")
    if len(df):
        df.to_csv(bg, sep="\t", header=False, index=False)
    else:
        open(bg, "w").close()
    bigfiles.bedgraph_to_bigwig(bg, args.sizes, os.path.join(outdir, f"{name}.bw"))


def lane_tables(lane, hits, ran, reg, sizes, palette, ramp, sliver: int = 20,
                segment_split: str = "mask+colour", conflict_threshold: int = 3,
                elements: bool = True):
    """Segment one lane on its own tools and build its two summary tables.

    Returns (seg_l, seg_bed, elem_bed, lane_tools). The lane is segmented
    again from the hits of its tools. The all-tool segmentation cannot be
    projected onto a lane, because mean divergence is pooled across tools
    when segments are built, and agreement and eligibility would also carry
    votes from tools outside the lane.
    """
    lane_tools = ran.subset([t for t in lane.tools if t in ran.tools])
    lane_hits = hits[hits.tool_id.isin(lane_tools.ids)]
    if not len(lane_tools) or not len(lane_hits):
        # No tool of this lane ran.
        return (pd.DataFrame(),
                summary.build_segment_bed(pd.DataFrame(), lane, [], ramp),
                pd.DataFrame(columns=summary.SUMMARY_COLS), lane_tools)
    summary.set_tool_bits({t.tool_id: t.bit for t in lane_tools})
    seg_l = segment.segment_all(lane_hits, lane_tools, reg, sizes,
                                conflict_depth_threshold=conflict_threshold)
    seg_l = segment.add_eligibility(seg_l, lane_tools, reg)
    runs = summary.coalesce_by_mask(seg_l, lane_tools, reg, mode=segment_split,
                                    palette=palette, sliver_bp=sliver)
    seg_bed = summary.build_segment_bed(runs, lane, lane_tools, ramp)
    if not elements:
        # The element merge is the expensive step; skip it when the element
        # style is switched off.
        return seg_l, seg_bed, pd.DataFrame(columns=summary.SUMMARY_COLS), lane_tools
    elem = summary.merge_for_display(seg_l, sliver_bp=sliver)
    ts, te = summary.core_runs(seg_l, elem, sliver_bp=sliver)
    elem_bed = summary.build_summary_bed(elem, lane_tools, reg, palette,
                                         thick=(ts, te))
    return seg_l, seg_bed, elem_bed, lane_tools


def summary_lane(lane, data: str, tools, ran_ids):
    """The lane as one summary counts it: its tools, and the word the hover
    puts before "tools" (`core TE tools`)."""
    if data == "core":
        ids = plan.core_tools(lane, tools, ran_ids)
        noun = f"core {lane.noun}".strip()
    else:
        ids = plan.all_tools(lane, tools, ran_ids)
        noun = lane.noun
    return dataclasses.replace(lane, tools=ids, noun=noun)


def check_lane_nesting(lanes, cover: dict, spans: dict, label: str) -> None:
    """Lanes whose tools all belong to another lane cannot cover more than it.

    For the default table: the TE and tandem lanes together cover no more
    than the combined lane, and exactly as much when every tool of the
    combined lane is in one of the two. *lanes* are the lanes of one summary.
    """
    have = {l.lane_id: set(l.tools) for l in lanes}
    for b in lanes:
        subs = [a for a in lanes if a is not b and have[a.lane_id]
                and have[a.lane_id] <= have[b.lane_id]]
        if not subs:
            continue
        union = summary.covered_bp(pd.concat([spans[a.lane_id] for a in subs],
                                             ignore_index=True))
        names = "+".join(a.lane_id for a in subs)
        same_tools = set().union(*(have[a.lane_id] for a in subs)) == have[b.lane_id]
        if union > cover[b.lane_id] or (same_tools and union != cover[b.lane_id]):
            sys.exit(f"error: {label} lanes {names} cover {union:,} bp together, "
                     f"but lane '{b.lane_id}' covers {cover[b.lane_id]:,} bp "
                     f"({'expected equal' if same_tools else 'expected no more'})")
        _log(f"{label} lane coverage OK: {names} = {union:,} bp "
             f"{'==' if same_tools else '<='} {b.lane_id} = {cover[b.lane_id]:,} bp")


def _bp(df) -> int:
    return int((df.chromEnd - df.chromStart).sum()) if len(df) else 0


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_summaries(args, outdir, p, hits, tools, ran, sizes, palette, lanes, ramp):
    """Write every `built` summary track of the plan.

    Each summary lane is segmented from the hits of its own tools, with a
    class registry made from those hits only. A Core lane therefore reads
    nothing that an extension tool brings. The support, fraction, divergence
    and single-tool tracks of a summary come from its combined lane.
    """
    ran_ids = set(ran.ids)
    by_id = {l.lane_id: l for l in lanes}
    want_elem = bool(p.get("lane", style="elem"))
    jobs = []
    for t in p.tracks:
        if t.status != plan.BUILT or t.kind == "pertool":
            continue
        key = ("complete" if t.data == "ext" else t.data, t.lane_id)
        if key not in jobs:
            jobs.append(key)
    cover, spans, core_support = {}, {}, None
    for data, lane_id in jobs:
        t0 = time.time()
        lane = summary_lane(by_id[lane_id], data, tools, ran_ids)
        lane_hits = hits[hits.tool_id.isin(lane.tools)]
        outside = set(lane_hits.tool_id.unique()) - set(lane.tools)
        if outside:
            sys.exit(f"error: {data} lane '{lane_id}' was given hits of {sorted(outside)}")
        reg = segment.ClassRegistry.build(lane_hits.canonical_path.unique())
        summary.set_registry(reg)
        seg_l, seg_bed, elem_bed, lane_tools = lane_tables(
            lane, lane_hits, ran, reg, sizes, palette, ramp, sliver=args.sliver,
            segment_split=args.segment_split,
            conflict_threshold=args.conflict_threshold, elements=want_elem)
        seg_l.to_parquet(os.path.join(args.work, f"segments_{data}_{lane_id}.parquet"),
                         index=False, compression="zstd")
        covered = _bp(seg_l)
        errs = [e for e in summary.check_lane(seg_l, seg_bed, elem_bed, lane_tools,
                                              split=args.segment_split)
                if want_elem or not e.startswith("elements cover")]
        n_ran = len(lane_tools)
        if len(seg_bed):
            if int(seg_bed.nEligible.max()) > n_ran:
                errs.append(f"nEligible reaches {int(seg_bed.nEligible.max())} "
                            f"with {n_ran} tool(s) run in the lane")
            want_score = np.round(1000 * seg_bed.nSupport.to_numpy().astype(int)
                                  / n_ran).astype(int)
            if not (seg_bed.score.to_numpy().astype(int) == want_score).all():
                errs.append("segment score is not round(1000 * nSupport / tools run)")
        if want_elem and len(elem_bed) and int(elem_bed.nEligible.max()) > n_ran:
            errs.append(f"element nEligible reaches {int(elem_bed.nEligible.max())} "
                        f"with {n_ran} tool(s) run in the lane")
        for row in p.get("lane", data=data, lane_id=lane_id):
            if row.status != plan.BUILT:
                continue
            if row.style == "seg":
                bed = seg_bed
                if p.hover_suffix and data != "core":
                    bed = seg_bed.assign(mouseOver=seg_bed.mouseOver + p.hover_suffix)
                got = _write_bigbed(bed, row.track, summary.SEGMENT_AS, 9, args, outdir)
            else:
                got = _write_bigbed(elem_bed, row.track, summary.SUMMARY_AS, 12,
                                    args, outdir, extra_index=["name"])
            if got != covered:
                errs.append(f"{row.file} covers {got:,} bp but the lane "
                            f"segmentation produced {covered:,} bp")
        if lane_id == plan.COMBINED_LANE:
            errs += build_combined_tracks(args, outdir, p, data, seg_l, seg_bed,
                                          lane_tools, tools, palette, core_support)
            if data == "core":
                sig = summary.build_signals(seg_l)["repeatSupport"]
                core_support = (sig[["chrom", "chromStart", "chromEnd"]],
                                float((sig.value * (sig.chromEnd - sig.chromStart)).sum()))
        if errs:
            sys.exit(f"error: {data} lane '{lane_id}' failed its checks:\n  "
                     + "\n  ".join(errs))
        cover[(data, lane_id)] = covered
        spans[(data, lane_id)] = seg_bed[["chrom", "chromStart", "chromEnd"]]
        _log(f"{data} lane {lane_id}: {n_ran} tool(s) ({', '.join(lane.tools)}), "
             f"{len(seg_bed):,} segments, {len(elem_bed):,} elements, "
             f"{covered:,} bp, {time.time() - t0:.0f}s")
        del seg_l, seg_bed, elem_bed
    # TE + tandem against combined, within each summary. A Complete lane that
    # is not built has the tools, and so the coverage, of the Core lane.
    for data in dict.fromkeys(d for d, _ in jobs):
        ls, cv, sp = [], {}, {}
        for l in lanes:
            sl = summary_lane(l, data, tools, ran_ids)
            key = (data, l.lane_id) if (data, l.lane_id) in cover else ("core", l.lane_id)
            if key not in cover or not sl.tools:
                continue
            ls.append(sl); cv[l.lane_id] = cover[key]; sp[l.lane_id] = spans[key]
        check_lane_nesting(ls, cv, sp, data)


def build_combined_tracks(args, outdir, p, data, seg_l, seg_bed, lane_tools,
                          tools, palette, core_support) -> list:
    """Support, fraction, divergence and single-tool tracks of one summary,
    from its combined-lane segmentation. Returns error strings."""
    errs = []
    sig = summary.build_signals(seg_l)
    lens = (seg_l.chromEnd - seg_l.chromStart).to_numpy()
    for row in p.get("support"):
        if row.status != plan.BUILT:
            continue
        if row.data == data and data in ("core", "partial"):
            _write_bigwig(_merge_equal(sig["repeatSupport"]), row.track, args, outdir)
        elif row.data == "ext" and data == "complete":
            mask = seg_l["mask"].to_numpy()
            n_ext = np.zeros(len(seg_l), dtype=int)
            for tid in row.tools:
                n_ext += (mask >> tools[tid].bit & 1).astype(int)
            ext = seg_l[["chrom", "chromStart", "chromEnd"]].assign(
                value=n_ext.astype(float))[n_ext > 0]
            _write_bigwig(_merge_equal(ext), row.track, args, outdir)
            # The stack must add up to the Complete count at every base.
            if core_support is not None:
                core_spans, core_sum = core_support
                total = float((seg_l.n_support.to_numpy() * lens).sum())
                stack = core_sum + float((ext.value * (ext.chromEnd - ext.chromStart)).sum())
                if stack != total:
                    errs.append(f"support stack sums to {stack:,.0f} tool-bases, "
                                f"the Complete combined lane to {total:,.0f}")
                union = summary.covered_bp(pd.concat(
                    [core_spans, ext[["chrom", "chromStart", "chromEnd"]]],
                    ignore_index=True))
                if union != int(lens.sum()):
                    errs.append(f"support stack covers {union:,} bp, the "
                                f"Complete combined lane {int(lens.sum()):,} bp")
    for row in p.get("frac", data=data):
        if row.status == plan.BUILT:
            _write_bigwig(_merge_equal(sig["repeatSupportFrac"]), row.track, args, outdir)
    for row in p.get("div", data=data):
        if row.status == plan.BUILT:
            _write_bigbed(summary.build_divergence_heat(seg_l), row.track, None, 9,
                          args, outdir)
    for row in p.get("unique", data=data):
        if row.status != plan.BUILT:
            continue
        bu = hub.build_tool_unique_bed(seg_l, lane_tools, palette)
        got = _write_bigbed(bu, row.track, hub.UNIQUE_AS, 9, args, outdir,
                            extra_index=["name"])
        one = seg_bed[seg_bed.nSupport.astype(int) == 1]
        if got != _bp(one):
            errs.append(f"{row.file} covers {got:,} bp, the combined-lane "
                        f"segments with one tool cover {_bp(one):,} bp")
        named = set(bu.tool.unique()) if len(bu) else set()
        if not named <= set(lane_tools.ids):
            errs.append(f"{row.file} names {sorted(named - set(lane_tools.ids))}, "
                        "outside the summary's tools")
        _log(f"{row.file}: {len(bu):,} features")
    return errs


def write_placeholders(args, outdir, p) -> None:
    """Zero-item files for the plan's empty rows (uniform layout)."""
    for row in p.tracks:
        if row.status != plan.EMPTY:
            continue
        empty = pd.DataFrame()
        if row.ext == "bw":
            _write_bigwig(empty, row.track, args, outdir)
        elif row.kind == "lane" and row.style == "seg":
            _write_bigbed(empty, row.track, summary.SEGMENT_AS, 9, args, outdir)
        elif row.kind == "lane":
            _write_bigbed(empty, row.track, summary.SUMMARY_AS, 12, args, outdir,
                          extra_index=["name"])
        elif row.kind == "div":
            _write_bigbed(empty, row.track, None, 9, args, outdir)
        elif row.kind == "unique":
            _write_bigbed(empty, row.track, hub.UNIQUE_AS, 9, args, outdir,
                          extra_index=["name"])
        else:
            _write_bigbed(empty, row.track, hub.PERTOOL_AS, 9, args, outdir,
                          extra_index=["name"])


def check_core_digest(args, outdir, p, runs, tools, lanes) -> None:
    """Core outputs must not change while the core inputs and config do not.

    Writes <work>/core_digest.tsv. If a previous file has the same input
    digest and another hash for a Core output, the build exits.
    """
    core_rows = [t for t in p.tracks if t.status == plan.BUILT and t.data == "core"]
    if not core_rows:
        return
    h = hashlib.sha256()
    core_ids = sorted({tid for t in core_rows for tid in t.tools})
    for tid in core_ids:
        h.update(f"{tid}\t{_sha256(runs[tid].bed)}\n".encode())
    for path in (args.sizes, args.alias, args.class_map, args.palette,
                 args.support_ramp, args.lanes, args.styles):
        if path:
            h.update(f"{os.path.basename(path)}\t{_sha256(path)}\n".encode())
    for tid in core_ids:
        t = tools[tid]
        h.update(f"{tid}\t{t.scope}\t{t.rm_fields_raw}\t{t.priority}\t{t.color}\t{t.bit}\n".encode())
    h.update(f"{args.sliver}\t{args.segment_split}\t{args.conflict_threshold}\t"
             f"{__version__}\n".encode())
    digest = h.hexdigest()
    now = {t.file: _sha256(os.path.join(outdir, t.file)) for t in core_rows}
    path = os.path.join(args.work, "core_digest.tsv")
    if os.path.exists(path):
        old = [l.rstrip("\n").split("\t") for l in open(path)][1:]
        changed = [f for d, f, s in old if d == digest and f in now and now[f] != s]
        if changed:
            sys.exit("error: Core outputs changed although the core inputs and "
                     f"config did not: {', '.join(changed)} (previous hashes in {path})")
    with open(path, "w") as fh:
        fh.write("input_digest\tfile\tsha256\n")
        for f, s in now.items():
            fh.write(f"{digest}\t{f}\t{s}\n")


def read_inputs(args, tools) -> tuple:
    """The run table of this build, and whether it is a test build."""
    if args.runs and args.bed:
        sys.exit("error: give --runs, or --bed with --test-inputs, not both")
    if args.runs:
        return plan.load_runs(args.runs), bool(args.test_inputs)
    if not args.bed:
        sys.exit("error: no inputs. Give --runs <tsv> (see docs/INPUT_FORMAT.md)")
    if not args.test_inputs:
        sys.exit("error: --bed is accepted only with --test-inputs. A production "
                 "build takes its inputs from a run table (--runs), written by "
                 "scripts/fetch_production_inputs.py")
    versions = dict(kv.split("=", 1) for kv in args.tool_version or [])
    runs = {}
    for kv in args.bed:
        tid, path = kv.split("=", 1)
        runs[tid] = plan.Run(tid, path, versions.get(tid, ""))
    return runs, True


def build(args: argparse.Namespace) -> int:
    t_start = time.time()
    if not plan.ACCESSION_RE.match(args.assembly):
        sys.exit(f"error: --assembly {args.assembly!r} is not a GenBank or RefSeq "
                 "assembly accession (GCA_ or GCF_, nine digits, a dot, a version)")
    if args.no_check and not args.test_inputs:
        sys.exit("error: --no-check is accepted only with --test-inputs")
    tools = vocab.ToolSet.load(args.tools)
    palette = vocab.Palette.load(args.palette)
    lanes = vocab.load_lanes(args.lanes, tools)
    styles = vocab.load_styles(args.styles)
    ramp = vocab.SupportRamp.load(args.support_ramp)
    runs, test = read_inputs(args, tools)
    try:
        unknown = sorted(set(runs) - {t.tool_id for t in tools})
        if unknown:
            raise plan.InputRefused(f"tools absent from {args.tools}: {unknown}")
        if not test:
            plan.check_sources(tools, runs,
                               vocab.load_production_sources(args.production_sources),
                               args.assembly)
        p = plan.plan_tracks(args.assembly, tools, lanes, styles, runs,
                             layout=args.layout,
                             build_kind="test" if test else "production")
    except plan.InputRefused as e:
        sys.exit(f"error: {e}")
    if not runs:
        sys.exit("error: the run table is empty; nothing to build")
    code = buildinfo.code_version()
    if not test and buildinfo.refuse_reason(code):
        sys.exit("error: a production build is stamped with the commit of "
                 "its code, and " + buildinfo.refuse_reason(code))

    outdir = os.path.join(args.out, args.assembly)
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(args.work, exist_ok=True)
    plan.write_plan(p, os.path.join(args.work, "track_plan.tsv"))
    _log(f"{p.kind} assembly, layout {p.layout}, {p.build_kind} build")
    if p.summaries == ("core",):
        _log("one summary: Core (no extension tool ran)")

    beds = {tid: r.bed for tid, r in runs.items()}
    hits, stats, unmapped, cmap, tools = ingest.ingest_all(
        beds, args.sizes, alias_path=args.alias,
        class_map_path=args.class_map, tools_path=args.tools)
    for t in tools:
        t.ran = t.tool_id in runs
        t.version = runs[t.tool_id].version if t.ran else ""
    ran = tools.subset([t.tool_id for t in tools if t.ran])
    _log(f"{len(ran)} tool(s) ran: {', '.join(ran.ids)}")
    _log(f"ingested {len(hits):,} hits")
    stats.to_csv(os.path.join(args.work, "ingest_stats.tsv"), sep="\t", index=False)
    if len(unmapped):
        unmapped.to_csv(os.path.join(args.work, "unmapped_labels.tsv"),
                        sep="\t", index=False)
        _log(f"WARNING: {len(unmapped)} label(s) unmapped -> "
             f"{args.work}/unmapped_labels.tsv (they fall back to bare 'repeat')")
    sizes = ingest.load_chrom_sizes(args.sizes)

    # No hub file is made from the all-tool segmentation. The analysis side
    # reads it from the work directory.
    if not args.no_all_tool_segmentation:
        reg = segment.ClassRegistry.build(hits.canonical_path.unique())
        summary.set_registry(reg)
        summary.set_tool_bits({t.tool_id: t.bit for t in ran})
        seg = segment.segment_all(hits, ran, reg, sizes,
                                  conflict_depth_threshold=args.conflict_threshold,
                                  progress=_log)
        seg = segment.add_eligibility(seg, ran, reg)
        _log(f"all tools: {len(seg):,} segments over {_bp(seg):,} bp")
        seg.to_parquet(os.path.join(args.work, "segments.parquet"),
                       index=False, compression="zstd")
        del seg

    in_a_lane = {t for lane in lanes for t in plan.all_tools(lane, tools, set(ran.ids))}
    unlaned = [t for t in ran.ids if t not in in_a_lane]
    if unlaned:
        _log(f"in no summary (per-tool track only): {', '.join(unlaned)}")
    build_summaries(args, outdir, p, hits, tools, ran, sizes, palette, lanes, ramp)
    _log("summary tracks written")

    for row in p.get("pertool"):
        if row.status != plan.BUILT:
            continue
        t = tools[row.tools[0]]
        df = hub.build_pertool_bed(hits[hits.tool_id == t.tool_id], t, palette)
        _write_bigbed(df, row.track, hub.PERTOOL_AS, 9, args, outdir,
                      extra_index=["name"])
    _log("per-tool tracks written")
    write_placeholders(args, outdir, p)

    # --- hub configuration -------------------------------------------------
    p.build = buildinfo.make_stamp(p, code, styles, cmap.version, runs)
    buildinfo.write(outdir, p.build)
    _log("build stamp: " + buildinfo.one_line(p.build))
    hub.write_trackdb(p, os.path.join(outdir, "trackDb.txt"),
                      vocab_version=cmap.version,
                      tool_track_colour=args.tool_track_colour, styles=styles)
    hub.write_docs(outdir, p, cmap, tools, runs, lanes=lanes, ramp=ramp,
                   settings={"segment_split": args.segment_split,
                             "sliver": args.sliver,
                             "tool_track_colour": args.tool_track_colour},
                   palette=palette, styles=styles)
    try:
        hub.write_hub_files(args.out, email=args.email, hub_name=args.hub_name,
                            short_label=args.hub_short_label,
                            long_label=args.hub_long_label,
                            one_file=args.one_file, test_inputs=test)
    except plan.InputRefused as e:
        sys.exit(f"error: {e}")
    _log(f"hub written to {outdir}")

    errs = hub.check_assembly_dir(outdir, p) + hub.check_hub(args.out, p.same_everywhere)
    if errs:
        sys.exit("error: the hub directory failed its checks:\n  " + "\n  ".join(errs))
    check_core_digest(args, outdir, p, runs, tools, lanes)

    if not args.no_check:
        if bigfiles.find_kent("hubCheck") is None and not test:
            sys.exit("error: hubCheck is not installed; a production build "
                     "does not end without it")
        rc, out = bigfiles.hub_check(os.path.join(args.out, "hub.txt"))
        if rc != 0:
            _log("hubCheck reported problems:\n" + out)
            return 1
        _log(f"hubCheck: {out.splitlines()[-1] if out else 'clean'}")

    _log(f"done in {time.time() - t_start:.0f}s")
    return 0


def cmd_session(args) -> int:
    """Write IGV session + genome descriptor for an already-built hub dir."""
    from . import igvsession

    hubdir = os.path.abspath(args.hub)
    if not os.path.isdir(hubdir):
        print(f"error: no such hub directory: {hubdir}", file=sys.stderr)
        return 1
    # The accession is the directory name -- that is the layout rule.
    accession = os.path.basename(hubdir.rstrip(os.sep))

    gpath = args.genome_out or os.path.join(
        os.path.dirname(os.path.abspath(args.out)) or ".",
        f"{accession}.genome.json")
    igvsession.write_genome_json(accession, gpath, name=args.name)
    igvsession.write_session(hubdir, args.out, accession, locus=args.locus)
    print(f"wrote {args.out} and {gpath}")
    print("  IGV: File > Genome > Load Genome from File...  then  File > Open Session...")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="vgptrack", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="build a hub assembly directory")
    b.add_argument("--assembly", required=True, help="accession, e.g. GCA_951799975.1")
    b.add_argument("--sizes", required=True, help="chrom.sizes for the assembly")
    b.add_argument("--alias", help="chromAlias.txt (recommended: tools name sequences "
                                   "by different authorities)")
    b.add_argument("--runs", help="run table: one row per tool run on the "
                   "assembly (tool_id, bed, version, run_accession, source_url, "
                   "source_checksum, converter, same_sequences)")
    b.add_argument("--bed", action="append", metavar="TOOL=PATH",
                   help="fixture input, one BED16 per tool; needs --test-inputs")
    b.add_argument("--tool-version", action="append", metavar="TOOL=VERSION",
                   help="version of a --bed input")
    b.add_argument("--test-inputs", action="store_true",
                   help="fixture inputs: skip the production-source check and "
                        "mark the build as a test build")
    b.add_argument("--layout", choices=plan.LAYOUTS, default="per-assembly",
                   help="per-assembly (default): only the tracks the assembly "
                        "has. uniform: identical file names and trackDb.txt "
                        "in every assembly directory, zero-item files where "
                        "a track has no data")
    b.add_argument("--one-file", action="store_true",
                   help="write a one-file hub.txt (useOneFile on) for a "
                        "one-assembly prototype; the default is hub.txt + "
                        "genomes.txt")
    b.add_argument("--no-all-tool-segmentation", action="store_true",
                   help="do not write <work>/segments.parquet (the all-tool "
                        "segmentation; no hub file is made from it)")
    b.add_argument("--styles", default="config/display_styles.tsv",
                   help="display styles table")
    b.add_argument("--production-sources", default="config/production_sources.tsv")
    b.add_argument("--out", default="hub", help="hub root (default: hub)")
    b.add_argument("--work", default="work", help="intermediate directory")
    b.add_argument("--email", default="", help="contact address for hub.txt")
    b.add_argument("--description", default="", help="species/assembly description")
    b.add_argument("--twobit", help="path/URL to the assembly .2bit for UCSC")
    b.add_argument("--tools", default="config/tools.tsv")
    b.add_argument("--class-map", default="config/class_map.tsv")
    b.add_argument("--palette", default="config/palette.tsv")
    b.add_argument("--conflict-threshold", type=int, default=3,
                   help="taxonomic depth at or below which intra-tool self-overlap "
                        "counts as a genuine conflict (default 3 = order)")
    b.add_argument("--sliver", type=int, default=20,
                   help="element tracks: segments this short are absorbed into "
                        "neighbours (default 20). Segment tracks keep them, "
                        "and draw a class conflict this short in the "
                        "neighbour's colour.")
    b.add_argument("--lanes", default="config/lanes.tsv",
                   help="summary lane table (default: config/lanes.tsv)")
    b.add_argument("--support-ramp", default="config/support_ramp.tsv",
                   help="segment shade by tool count (the hue is the class colour)")
    b.add_argument("--segment-split", choices=summary.SEGMENT_SPLITS,
                   default="mask+colour",
                   help="segment tracks: cut where the supporting-tool set or "
                        "the class colour changes (mask+colour, default), only "
                        "where the tool set changes (mask), or wherever any "
                        "tool's class changes (mask+class)")
    b.add_argument("--tool-track-colour", choices=hub.TOOL_TRACK_COLOURS,
                   default="tool",
                   help="per-tool tracks: draw every feature in the tool's "
                        "colour (tool, default) or in its class colour (class)")
    b.add_argument("--no-check", action="store_true",
                   help="skip hubCheck; needs --test-inputs")
    # A distinct --hub-name makes a hub that coexists with the shared one on
    # hubSpace: separate folder, separate hub identity, so a saved session
    # pointing at the shared hub is untouched while a prototype is iterated.
    b.add_argument("--hub-name", default="",
                   help=f"hub identifier in hub.txt (default: {hub.DEFAULT_HUB_NAME})")
    b.add_argument("--hub-short-label", default="",
                   help="hub shortLabel (default: %s)" % hub.DEFAULT_SHORT_LABEL)
    b.add_argument("--hub-long-label", default="",
                   help="hub longLabel (default: the standard description)")
    b.set_defaults(func=build)

    s = sub.add_parser("session", help="write IGV session + genome files for a built hub")
    s.add_argument("--hub", required=True, help="assembly directory, e.g. hub/GCA_951799975.1")
    s.add_argument("--out", default="igv_session.xml", help="session XML path")
    s.add_argument("--genome-out", help="genome descriptor path "
                                        "(default: <accession>.genome.json beside --out)")
    s.add_argument("--locus", default="", help="opening locus, e.g. OX637595.1:3614000-3620400")
    s.add_argument("--name", default="", help="genome display name")
    s.set_defaults(func=cmd_session)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
