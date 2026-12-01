"""End-to-end driver: BED16 inputs -> validated UCSC/IGV hub directory.

    python -m vgptrack.cli build \
        --assembly GCA_951799975.1 \
        --sizes data/GCA_951799975.1.chrom.sizes \
        --alias data/GCA_951799975.1.chromAlias.txt \
        --bed rm2=/path/rm2.bed --bed edta=/path/edta.bed \
        --out hub

Every tool named with --bed must exist in config/tools.tsv. Tools listed in the
manifest but NOT given a --bed are treated as "did not run": they are excluded
from support denominators, and an EMPTY bigBed is still written for them so the
set of filenames is identical across every assembly directory (a UCSC contrib
requirement -- one trackDb serves all assemblies).
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

from . import bigfiles, hub, ingest, segment, summary, vocab


def _log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _write_bigbed(df: pd.DataFrame, name: str, as_text: str, standard: int,
                  args, outdir: str, extra_index=None) -> int:
    """Write *df* as <outdir>/<name>.bb and return the bases it covers."""
    as_path = os.path.join(args.work, f"{name}.as")
    with open(as_path, "w") as fh:
        fh.write(as_text)
    bed_path = os.path.join(args.work, f"{name}.bed")
    df.sort_values(["chrom", "chromStart"], kind="stable").to_csv(
        bed_path, sep="\t", header=False, index=False)
    out_bb = os.path.join(outdir, f"{name}.bb")
    bigfiles.bed_to_bigbed(bed_path, args.sizes, out_bb, as_file=as_path,
                           bed_type=bigfiles.bed_type_from_as(as_text, standard),
                           extra_index=extra_index)
    info = bigfiles.bigfile_info(out_bb)
    return int(str(info.get("basesCovered", "0")).replace(",", ""))


def lane_tables(lane, hits, ran, reg, sizes, palette, ramp, sliver: int = 20,
                segment_split: str = "mask+colour", conflict_threshold: int = 3):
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
        # No tool of this lane ran. Empty tables are still written to files,
        # because one trackDb serves every assembly directory.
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
    elem = summary.merge_for_display(seg_l, sliver_bp=sliver)
    ts, te = summary.core_runs(seg_l, elem, sliver_bp=sliver)
    elem_bed = summary.build_summary_bed(elem, lane_tools, reg, palette,
                                         thick=(ts, te))
    return seg_l, seg_bed, elem_bed, lane_tools


def build_lanes(args, outdir, hits, ran, reg, sizes, palette, lanes, ramp):
    """Write the segment and element bigBeds of every lane.

    Returns ({lane_id: covered bp}, {lane_id: segment intervals}). Exits if a
    lane fails a check.
    """
    cover, spans = {}, {}
    for lane in lanes:
        t0 = time.time()
        seg_l, seg_bed, elem_bed, lane_tools = lane_tables(
            lane, hits, ran, reg, sizes, palette, ramp, sliver=args.sliver,
            segment_split=args.segment_split,
            conflict_threshold=args.conflict_threshold)
        dropped = [t for t in lane.tools if t not in ran.tools]
        if len(seg_l):
            seg_l.to_parquet(os.path.join(args.work, f"segments_{lane.lane_id}.parquet"),
                             index=False, compression="zstd")
        covered = int((seg_l.chromEnd - seg_l.chromStart).sum()) if len(seg_l) else 0
        errs = summary.check_lane(seg_l, seg_bed, elem_bed, lane_tools,
                                  split=args.segment_split)
        got_seg = _write_bigbed(seg_bed, lane.seg_track, summary.SEGMENT_AS, 9,
                                args, outdir)
        got_elem = _write_bigbed(elem_bed, lane.elem_track, summary.SUMMARY_AS, 12,
                                 args, outdir, extra_index=["name"])
        for name, got in ((lane.seg_track, got_seg), (lane.elem_track, got_elem)):
            if got != covered:
                errs.append(f"{name}.bb covers {got:,} bp but the lane "
                            f"segmentation produced {covered:,} bp")
        if errs:
            sys.exit(f"error: lane '{lane.lane_id}' failed its checks:\n  "
                     + "\n  ".join(errs))
        cover[lane.lane_id] = covered
        spans[lane.lane_id] = seg_bed[["chrom", "chromStart", "chromEnd"]]
        _log(f"lane {lane.lane_id}: {len(lane_tools)} tool(s)"
             + (f" ({', '.join(dropped)} did not run)" if dropped else "")
             + f", {len(seg_bed):,} segments, {len(elem_bed):,} elements, "
             f"{covered:,} bp, {time.time() - t0:.0f}s")
        del seg_l, seg_bed, elem_bed
    return cover, spans


def check_lane_nesting(lanes, ran, cover: dict, spans: dict) -> None:
    """Lanes whose tools all belong to another lane cannot cover more than it.

    For the default table: the TE and tandem lanes together cover no more
    than the combined lane, and exactly as much when every tool of the
    combined lane is in one of the two.
    """
    have = {l.lane_id: {t for t in l.tools if t in ran.tools} for l in lanes}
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
            sys.exit(f"error: lanes {names} cover {union:,} bp together, but "
                     f"lane '{b.lane_id}' covers {cover[b.lane_id]:,} bp "
                     f"({'expected equal' if same_tools else 'expected no more'})")
        _log(f"lane coverage OK: {names} = {union:,} bp "
             f"{'==' if same_tools else '<='} {b.lane_id} = {cover[b.lane_id]:,} bp")


def build(args: argparse.Namespace) -> int:
    t_start = time.time()
    beds = dict(kv.split("=", 1) for kv in args.bed)
    outdir = os.path.join(args.out, args.assembly)
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(args.work, exist_ok=True)

    tools = vocab.ToolSet.load(args.tools)
    palette = vocab.Palette.load(args.palette)

    known = {t.tool_id for t in tools}
    unknown = set(beds) - known
    if unknown:
        sys.exit(f"error: --bed named tools absent from {args.tools}: {sorted(unknown)}\n"
                 f"       add a row for each, or correct the tool_id. Known: {sorted(known)}")

    hits, stats, unmapped, cmap, tools = ingest.ingest_all(
        beds, args.sizes, alias_path=args.alias,
        class_map_path=args.class_map, tools_path=args.tools)

    # The manifest may claim ran=yes; the BED files on THIS command line are the
    # authority for what actually ran in THIS build. But a tool the manifest
    # documents as having produced hits, omitted from --bed, is far more likely
    # a forgotten input than a deliberate exclusion: it silently ships as a
    # zero-feature track and lowers the support ceiling everywhere. Name it.
    regressed = [t.tool_id for t in tools if t.ran and t.tool_id not in beds]
    for t in tools:
        t.ran = t.tool_id in beds
    ran = tools.subset([t.tool_id for t in tools if t.ran])
    if not ran:
        sys.exit("error: no --bed inputs given; nothing to build")
    _log(f"{len(ran)} tool(s) ran: {', '.join(ran.ids)}; "
         f"{len(tools) - len(ran)} placeholder(s)")
    if regressed and not args.allow_missing:
        sys.exit(f"error: {args.tools} records ran=yes for {regressed}, but no "
                 f"--bed was given, so they would ship as empty tracks and\n"
                 f"       reduce the repeatSupport ceiling. Supply the input(s), "
                 f"set ran=no in the manifest if the tool genuinely has no\n"
                 f"       coordinates for this assembly, or pass "
                 f"--allow-missing to build anyway.")
    if regressed:
        _log(f"WARNING: building without {regressed} despite ran=yes in "
             f"{args.tools}; they ship as empty tracks")
    _log(f"ingested {len(hits):,} hits")
    stats.to_csv(os.path.join(args.work, "ingest_stats.tsv"), sep="\t", index=False)
    if len(unmapped):
        unmapped.to_csv(os.path.join(args.work, "unmapped_labels.tsv"),
                        sep="\t", index=False)
        _log(f"WARNING: {len(unmapped)} label(s) unmapped -> "
             f"{args.work}/unmapped_labels.tsv (they fall back to bare 'repeat')")

    sizes = ingest.load_chrom_sizes(args.sizes)

    reg = segment.ClassRegistry.build(hits.canonical_path.unique())
    summary.set_registry(reg)
    summary.set_tool_bits({t.tool_id: t.bit for t in ran})

    seg = segment.segment_all(hits, ran, reg, sizes,
                              conflict_depth_threshold=args.conflict_threshold,
                              progress=_log)
    seg = segment.add_eligibility(seg, ran, reg)
    _log(f"{len(seg):,} segments over {int((seg.chromEnd - seg.chromStart).sum()):,} bp")
    seg.to_parquet(os.path.join(args.work, "segments.parquet"),
                   index=False, compression="zstd")

    # --- summary lanes: segments and elements, once per lane ----------------
    lanes = vocab.load_lanes(args.lanes, tools)
    ramp = vocab.SupportRamp.load(args.support_ramp)
    in_a_lane = {t for lane in lanes for t in lane.tools}
    unlaned = [t for t in ran.ids if t not in in_a_lane]
    if unlaned:
        _log(f"in no summary lane (per-tool track only): {', '.join(unlaned)}")
    lane_cover, lane_spans = build_lanes(args, outdir, hits, ran, reg, sizes, palette,
                             lanes, ramp)
    check_lane_nesting(lanes, ran, lane_cover, lane_spans)
    del lane_spans
    summary.set_tool_bits({t.tool_id: t.bit for t in ran})

    # --- signals -----------------------------------------------------------
    for name, df in summary.build_signals(seg).items():
        bg = os.path.join(args.work, f"{name}.bedGraph")
        df.to_csv(bg, sep="\t", header=False, index=False)
        bigfiles.bedgraph_to_bigwig(bg, args.sizes, os.path.join(outdir, f"{name}.bw"))
    heat = summary.build_divergence_heat(seg)
    heat_bed = os.path.join(args.work, "repeatDivergenceHeat.bed")
    heat.to_csv(heat_bed, sep="\t", header=False, index=False)
    bigfiles.bed_to_bigbed(heat_bed, args.sizes,
                           os.path.join(outdir, "repeatDivergenceHeat.bb"),
                           bed_type="bed9")
    _log("signal tracks written")

    # --- per-tool + discordance -------------------------------------------
    pt_as = os.path.join(args.work, "repeatByTool.as")
    open(pt_as, "w").write(hub.PERTOOL_AS)
    for t in tools:
        out_bb = os.path.join(outdir, f"repeat_{t.tool_id}.bb")
        if t.ran:
            df = hub.build_pertool_bed(hits[hits.tool_id == t.tool_id], t, palette)
        else:
            df = pd.DataFrame(columns=hub.pertool_columns())  # empty placeholder
        p = os.path.join(args.work, f"repeat_{t.tool_id}.bed")
        df.sort_values(["chrom", "chromStart"], kind="stable").to_csv(
            p, sep="\t", header=False, index=False)
        bigfiles.bed_to_bigbed(p, args.sizes, out_bb, as_file=pt_as,
                               bed_type=bigfiles.bed_type_from_as(hub.PERTOOL_AS, 9),
                               extra_index=["name"])
    _log("per-tool tracks written")

    u_as = os.path.join(args.work, "toolUnique.as")
    open(u_as, "w").write(hub.UNIQUE_AS)
    bu = hub.build_tool_unique_bed(seg, ran, palette)
    p = os.path.join(args.work, "toolUnique.bed")
    bu.sort_values(["chrom", "chromStart"], kind="stable").to_csv(
        p, sep="\t", header=False, index=False)
    bigfiles.bed_to_bigbed(p, args.sizes, os.path.join(outdir, "toolUnique.bb"),
                           as_file=u_as,
                           bed_type=bigfiles.bed_type_from_as(hub.UNIQUE_AS, 9),
                           extra_index=["name"])
    _log(f"toolUnique.bb: {len(bu):,} features")

    # --- hub configuration -------------------------------------------------
    hub.write_trackdb(ran, os.path.join(outdir, "trackDb.txt"), palette,
                      tools=list(tools), vocab_version=cmap.version, lanes=lanes,
                      tool_track_colour=args.tool_track_colour)
    hub.write_docs(outdir, args.assembly, cmap, ran, lanes=lanes, ramp=ramp,
                   settings={"segment_split": args.segment_split,
                             "sliver": args.sliver,
                             "tool_track_colour": args.tool_track_colour},
                   palette=palette)

    hub.write_hub_files(args.out, args.assembly, args.twobit,
                        email=args.email, description=args.description,
                        hub_name=args.hub_name, short_label=args.hub_short_label,
                        long_label=args.hub_long_label)
    _log(f"hub written to {outdir}")

    if not args.no_check:
        rc, out = bigfiles.hub_check(os.path.join(args.out, "hub.txt"))
        if rc != 0:
            _log("hubCheck reported problems:\n" + out)
            return 1
        _log("hubCheck clean")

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
    b.add_argument("--bed", action="append", required=True, metavar="TOOL=PATH",
                   help="repeat to give one BED16 per tool")
    b.add_argument("--out", default="hub", help="hub root (default: hub)")
    b.add_argument("--work", default="work", help="intermediate directory")
    b.add_argument("--email", default="", help="contact address for hub.txt")
    b.add_argument("--allow-missing", action="store_true",
                   help="build even if a tool with ran=yes in the manifest has "
                        "no --bed (it ships as an empty track)")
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
    b.add_argument("--no-check", action="store_true", help="skip hubCheck")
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
