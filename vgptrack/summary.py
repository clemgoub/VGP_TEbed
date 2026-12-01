"""Build the summary tracks and their companion bigWig signals.

Two designs are built for every lane of config/lanes.tsv (a lane is a named
subset of the tools):

  elements  (repeatElem*, BED12+)  adjacent compatible segments merged into
                                   one feature per repeat element. This is the
                                   older repeatSummary design, described below.
  segments  (repeatSeg*, BED9+)    one feature per change of the supporting
                                   tool set, labelled and coloured by the
                                   number of tools. See coalesce_by_mask and
                                   build_segment_bed.

The element track answers, for any locus, the questions from the design brief:

  repeat or not          presence of a feature
  how many tools         `score` (support fraction), `n_support` field, and the
                         per-tool support string in the mouseover
  TE or other            consensus class path + colour
  classification agreed? `agree_depth` / `conflict_depth` fields, and the
                         itemRgb switches to the conflict colour when tools
                         disagree at or above class level
  relation to consensus  mean RepeatMasker divergence from the family model

DISPLAY MERGING. Segmentation emits a new segment whenever ANY per-tool state
changes, which yields 4.3M segments -- too fine to browse and mostly invisible
at any practical zoom. For display, adjacent segments are merged when they share
the display key (support mask, consensus class, agreement depth, conflict
depth). Merging is display-only: work/segments.parquet keeps the full
resolution, and the per-base bigWigs are built from the unmerged segments so no
signal is lost.

BED12 GEOMETRY. The previously-undefined BED12 fields are put to work:
  thickStart/thickEnd  the high-confidence CORE -- the contiguous stretch where
                       every eligible tool agrees. Renders as a solid block
                       inside a thinner outline, so a glance separates
                       "all tools agree" from "one tool's guess".
  itemRgb              consensus class colour (or the conflict colour)
  score                support fraction scaled 0-1000, driving greyscale density
"""

from __future__ import annotations

import numpy as np
import pandas as pd

# autoSql for the element tracks. Field order must match the BED12+ output.
SUMMARY_AS = """table repeatElements
"Multi-tool repeat annotation consensus, one feature per merged element"
    (
    string  chrom;          "Reference sequence chromosome or scaffold"
    uint    chromStart;     "Start position in chromosome"
    uint    chromEnd;       "End position in chromosome"
    string  name;           "Consensus class (short)"
    uint    score;          "Support fraction x1000"
    char[1] strand;         "+ or - or . for unknown"
    uint    thickStart;     "Start of high-confidence core"
    uint    thickEnd;       "End of high-confidence core"
    uint    reserved;       "RGB colour by consensus class"
    int     blockCount;     "Number of blocks"
    int[blockCount] blockSizes;  "Block sizes"
    int[blockCount] chromStarts; "Block start positions"
    string  consensusClass; "Consensus classification (full path)"
    uint    nSupport;       "Number of distinct tools calling a repeat here"
    uint    nEligible;      "Number of tools able to call this class"
    uint    nClassify;      "Number of tools asserting a class beyond bare repeat"
    lstring supportingTools; "Which tools support this call"
    string  agreement;      "Deepest level of classification agreement"
    string  conflict;       "Level at which tools first disagree, if any"
    lstring perToolClass;   "Classification from each tool"
    string  meanDivergence; "Mean divergence from family consensus (%)"
    string  evidence;       "Structural or homology evidence"
    string  flags;          "Quality flags"
    lstring mouseOver;      "Composed hover summary"
    )
"""

# Column order of the element BED, for writing an empty table when no tool of
# a lane ran. Must match build_summary_bed and SUMMARY_AS.
SUMMARY_COLS = ["chrom", "chromStart", "chromEnd", "name", "score", "strand",
                "thickStart", "thickEnd", "itemRgb", "blockCount", "blockSizes",
                "chromStarts", "consensusClass", "nSupport", "nEligible",
                "nClassify", "supportingTools", "agreement", "conflict",
                "perToolClass", "meanDivergence", "evidence", "flags", "mouseOver"]

LEVEL_NAMES = {0: "none", 1: "repeat", 2: "TE vs tandem", 3: "class",
               4: "order", 5: "superfamily"}
CONFLICT_RGB = "0,0,0"


def _weighted_mode(gid: np.ndarray, values: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Per-group value carrying the most total weight (bp), groups = 0..G-1 sorted."""
    tmp = pd.DataFrame({"g": gid, "v": values, "w": weights})
    bp = tmp.groupby(["g", "v"], sort=False).w.sum().reset_index()
    pick = bp.loc[bp.groupby("g", sort=True).w.idxmax()].sort_values("g")
    return pick.v.to_numpy()


def _sliver_sources(seg: pd.DataFrame, sliver_bp: int = 20):
    """For each (sorted) segment, the row whose class and conflict it takes.

    A sliver (<= sliver_bp) that touches the segment before it takes them from
    the nearest row to its left that is not such a sliver. Every other row is
    its own source. Returns (adj, src_idx): whether the row touches the one
    before it, and the index of its source row.
    """
    n = len(seg)
    adj = np.zeros(n, dtype=bool)
    adj[1:] = ((seg.chromStart.to_numpy()[1:] == seg.chromEnd.to_numpy()[:-1]) &
               (seg.chrom.to_numpy()[1:] == seg.chrom.to_numpy()[:-1]))
    sliver = (seg.chromEnd - seg.chromStart).to_numpy() <= sliver_bp
    own = ~(sliver & adj)
    if n:
        own[0] = True
    return adj, np.maximum.accumulate(np.where(own, np.arange(n), -1))


def absorbed_conflicts(seg: pd.DataFrame, sliver_bp: int = 20):
    """Class conflicts that the element track absorbs into a neighbour.

    Returns (absorbed, src_idx). ``absorbed`` marks the rows of *seg* (sorted)
    that carry a conflict at class level or above while the element they
    belong to does not: slivers of ``sliver_bp`` or less, attached to the
    segment on their left. ``src_idx`` is the row each one is attached to.
    The segment track draws these rows in the colour of that row, so a black
    segment lies inside a black element.
    """
    n = len(seg)
    if n == 0:
        return np.zeros(0, dtype=bool), np.zeros(0, dtype=np.int64)
    _, src_idx = _sliver_sources(seg, sliver_bp)
    gid = _element_groups(seg, sliver_bp)
    cd = seg.conflict_depth.to_numpy()
    lens = (seg.chromEnd - seg.chromStart).to_numpy()
    elem_state = conflict_state(_element_conflict(gid, cd, lens, sliver_bp))[gid]
    return (conflict_state(cd) == 2) & (elem_state != 2), src_idx


def _element_groups(seg: pd.DataFrame, sliver_bp: int = 20) -> np.ndarray:
    """Group ids assigning each (sorted) segment to a display ELEMENT.

    THE single grouping rule -- merge_for_display and _core_intervals both use
    it; they diverged once (thickStart landed outside its element) and must
    not again. An element is a maximal run of genomically adjacent segments
    whose consensus classes are COMPATIBLE (one path a prefix of the other)
    and whose conflict state matches. There are three states: no conflict,
    conflict below class level, and conflict at class level or above (the
    one drawn in the conflict colour). A conflicted stretch never merges into
    an unconflicted one (compatibility alone fuses a Jockey segment with a
    neighbouring class-conflicted `repeat:TE` truncation), and a
    class-conflicted stretch never merges into one whose tools only differ
    on superfamily. With two states the latter did merge, and the element
    then took the class conflict for its whole length: at
    OX637609.1:14,998,063-14,998,395 a 151 bp core that four tools call
    DNA/TIR was drawn as "Class disputed" because of its 181 bp flank
    (user-reported).

    Slivers (<= sliver_bp, boundary jitter between tools) never start a new
    group -- but must not BRIDGE a genuine class change either. The old rule
    (compat |= sliver) made a sliver unconditionally transparent, so a 7 bp
    CACTA fragment at a tandem/CACTA junction fused two rm2+pantera tandem
    runs into an EDTA-only CACTA element (user-reported at
    OX637609.1:15,055,585-15,056,636, a 1051 bp "DNA 2/5" feature mostly
    single-tool inside). Each sliver instead INHERITS the class/conflict of
    the nearest non-sliver to its left in the same adjacent run, and
    compatibility is evaluated on those effective values: the sliver joins
    its left neighbour, while the sliver|right boundary compares the real
    flanking classes, so a genuine change still splits.
    """
    n = len(seg)
    adj, src_idx = _sliver_sources(seg, sliver_bp)
    cp = seg.consensus_path.to_numpy()
    cf = seg.conflict_depth.to_numpy()
    cp_eff = cp[src_idx]
    cf_eff = conflict_state(cf)[src_idx]
    compat = np.zeros(n, dtype=bool)
    compat[1:] = np.fromiter(
        (a.startswith(b) or b.startswith(a)
         for a, b in zip(cp_eff[:-1], cp_eff[1:])),
        dtype=bool, count=n - 1)
    same_conflict = np.zeros(n, dtype=bool)
    same_conflict[1:] = cf_eff[1:] == cf_eff[:-1]
    return np.cumsum(~(adj & compat & same_conflict)) - 1


def _need_class_mask(seg: pd.DataFrame) -> None:
    """Fail on a segment table written before resolve_agreement recorded
    which class votes it counted."""
    if len(seg) and "class_mask" not in seg:
        raise ValueError("segments have no class_mask column; they were "
                         "written by an older build and must be re-segmented")


def conflict_state(conflict_depth) -> np.ndarray:
    """0 = no conflict, 1 = conflict below class level, 2 = conflict at class
    level or above. State 2 is what the tracks draw in the conflict colour."""
    cd = np.asarray(conflict_depth)
    return np.where(cd < 0, 0, np.where(cd <= 2, 2, 1)).astype(np.int8)


def _element_conflict(gid, conflict_depth, lens, sliver_bp) -> np.ndarray:
    """Shallowest conflict among an element's runs longer than *sliver_bp*.

    Absorbed slivers are left out: a few bases of class conflict at a
    boundary must not turn a whole element into a class conflict. An element
    made only of slivers falls back to all of its runs. -1 = no conflict.
    """
    cd = np.asarray(conflict_depth).astype(np.int64)
    starts = np.flatnonzero(np.r_[True, gid[1:] != gid[:-1]])
    big = np.asarray(lens) > sliver_bp
    none = 127
    m_big = np.minimum.reduceat(np.where((cd >= 0) & big, cd, none), starts)
    m_all = np.minimum.reduceat(np.where(cd >= 0, cd, none), starts)
    has_big = np.maximum.reduceat(big.astype(np.uint8), starts) > 0
    out = np.where(has_big, m_big, m_all)
    return np.where(out == none, -1, out)


def merge_for_display(seg: pd.DataFrame, sliver_bp: int = 20) -> pd.DataFrame:
    """Merge segments into display ELEMENTS.

    Keying the merge on the support mask produces 4.1M features with a median
    length of 43 bp, because the dominant boundary cause (2.39M of 3.15M
    adjacent pairs) is tools disagreeing about where an element starts and
    stops. Those slivers are not separate biological features -- they are the
    boundary jitter itself, and the BED12 geometry is a better place to show it
    than the feature count.

    So an element is a maximal run of covered, genomically adjacent bases whose
    consensus classes remain COMPATIBLE (one path a prefix of the other). Tool
    boundary disagreement is absorbed into the element and re-emerges as the
    thick core (see ``_core_intervals``): outline = union of tools, solid core =
    where every eligible tool agrees. A genuine class change still splits the
    element, so distinct neighbouring repeats stay distinct.

    Full resolution is retained in work/segments.parquet and in the per-base
    bigWigs; nothing here is lost, only displayed differently.
    """
    _need_class_mask(seg)
    seg = seg.sort_values(["chrom", "chromStart"], kind="stable").reset_index(drop=True)
    gid = _element_groups(seg, sliver_bp)

    lens = (seg.chromEnd - seg.chromStart).to_numpy()
    seg2 = seg.assign(
        _w=lens,
        _dw=np.where(np.isnan(seg.mean_div.to_numpy()), 0.0,
                     seg.mean_div.to_numpy() * lens),
        _dn=np.where(np.isnan(seg.mean_div.to_numpy()), 0, lens),
        _sw=seg.support_frac.to_numpy() * lens,
        # peak support marks the bases that will become the thick core
        _peak=(seg.support_frac.to_numpy() >= 0.999),
    )
    g = seg2.groupby(gid, sort=False)
    out = pd.DataFrame({
        "chrom": g.chrom.first().to_numpy(),
        "chromStart": g.chromStart.min().to_numpy(),
        "chromEnd": g.chromEnd.max().to_numpy(),
        # Union of every tool touching the element, and of every tool eligible.
        "mask": g["mask"].apply(lambda s: np.bitwise_or.reduce(s.to_numpy())).to_numpy(),
        "vote_mask": g.vote_mask.apply(lambda s: np.bitwise_or.reduce(s.to_numpy())).to_numpy(),
        "struct_mask": g.struct_mask.apply(lambda s: np.bitwise_or.reduce(s.to_numpy())).to_numpy(),
        "eligible_mask": g.eligible_mask.apply(lambda s: np.bitwise_or.reduce(s.to_numpy())).to_numpy(),
        "n_support_max": g.n_support.max().to_numpy(),
        # length-weighted mode, NOT max: a single bp-scale sliver whose
        # consensus fell to bare `repeat` makes every tool eligible there,
        # and max() let that sliver inflate the whole element's denominator
        # (user-reported: an element reading 5/5 over >95% of its length
        # displayed as "5/10 tools"). The dominant value by bp is what the
        # element actually is.
        "n_eligible": _weighted_mode(gid, seg.n_eligible.to_numpy(), lens),
        # Deepest consensus reached anywhere in the element. Compatibility is
        # the merge condition, so the deepest path subsumes all the others.
        "agree_depth": g.agree_depth.max().to_numpy(),
        # SHALLOWEST conflict among the element's runs, not the mildest:
        # max() understated disagreement. Absorbed slivers do not count (see
        # _element_conflict): they are boundary jitter, and letting one base
        # of Class I / Class II disagreement decide marked 45.6 Mb of the
        # goby combined lane as class-conflicted without a class conflict of
        # its own.
        "conflict_depth": _element_conflict(gid, seg.conflict_depth.to_numpy(),
                                            lens, sliver_bp),
        "core_bp": g._peak.sum().to_numpy(),
        "_wsum": g._w.sum().to_numpy(),
    })
    # Tools whose class vote was counted in at least one run of the element.
    el_starts = np.flatnonzero(np.r_[True, gid[1:] != gid[:-1]])
    out["class_mask"] = np.bitwise_or.reduceat(seg.class_mask.to_numpy(), el_starts)
    idx_deep = g.agree_depth.idxmax().to_numpy()
    out["consensus_id"] = seg.consensus_id.to_numpy()[idx_deep]
    out["consensus_path"] = seg.consensus_path.to_numpy()[idx_deep]

    # An element can span a sub-interval where tools reach superfamily consensus
    # AND another where they diverge at class level. Reporting "superfamily
    # agreement" alongside "class conflict" is self-contradictory, so agreement
    # is capped at the first level of conflict and the consensus path is
    # truncated to match. The element then reads honestly: "three tools agree
    # this is a TE, they disagree about Class I vs Class II."
    cdv = out.conflict_depth.to_numpy()
    capped = np.where(cdv >= 0, np.minimum(out.agree_depth.to_numpy(), cdv),
                      out.agree_depth.to_numpy())
    need = capped < out.agree_depth.to_numpy()
    if need.any():
        cp_out = out.consensus_path.to_numpy().copy()
        trunc = [":".join(p.split(":")[:d]) if d > 0 else "repeat"
                 for p, d in zip(cp_out[need], capped[need])]
        cp_out[need] = trunc
        out["consensus_path"] = cp_out
        out["consensus_id"] = [registry_index_lookup(p) for p in cp_out]
    out["agree_depth"] = capped
    out["n_support"] = out.n_support_max
    # n_support is the largest number of tools that overlap at one base of the
    # element. n_eligible is the eligible count that covers the most bases
    # (_weighted_mode). The two can come from different segments: a tandem
    # finder that overlaps a short stretch of a DNA element is eligible only
    # where it calls (see add_eligibility), and one such element read
    # "detected by 5/4 eligible tools". A tool that called is eligible, so
    # raise n_eligible to n_support where it is lower.
    out["n_eligible"] = np.maximum(out.n_eligible.to_numpy(),
                                   out.n_support.to_numpy())
    dsum = g._dw.sum().to_numpy(); dn = g._dn.sum().to_numpy()
    out["mean_div"] = np.where(dn > 0, dsum / np.maximum(dn, 1), np.nan)
    # Length-weighted support fraction: how much of the element is agreed on.
    out["support_frac"] = g._sw.sum().to_numpy() / np.maximum(out._wsum.to_numpy(), 1)
    out["core_frac"] = out.core_bp / np.maximum(out._wsum, 1)
    # Per-tool class for the mouseover: take each tool's DEEPEST classification
    # anywhere in the element, not its class at the single deepest-consensus
    # segment. A tool that classifies most of an element but abstains on a few
    # bases should be reported by what it actually said. A class whose vote
    # was counted ranks above one that was not (see class_mask), so a tool
    # with a counted class in the element is reported by that class.
    seg_cm = seg.class_mask.to_numpy()
    for t in [c[4:] for c in seg.columns if c.startswith("cls_")]:
        col = seg[f"cls_{t}"].to_numpy()
        dep = np.where(col > 0, registry_depth_lookup(col), -1)
        if t in _TOOL_BITS:
            was_counted = (seg_cm >> _TOOL_BITS[t] & 1).astype(bool) & (col > 0)
            dep = dep + np.where(was_counted, 64, 0)
        tmp = pd.DataFrame({"g": gid, "cls": col, "dep": dep})
        pick = tmp.groupby("g", sort=False).dep.idxmax().to_numpy()
        out[f"cls_{t}"] = col[pick]
    # CORROBORATION CAP, element level. Each segment's consensus already obeys
    # the quorum rule (segment.py _cascade_body), but the merge picks the
    # DEEPEST segment's consensus for the whole element -- and a lone-voter
    # segment legitimately deepens to its tool's full path. An element that
    # mixes edta-only stretches (consensus Helitron, sole voter) with
    # edta+pantera stretches (consensus ClassII, corroborated) would therefore
    # read "Helitron" again: the same overstatement the segment rule fixed,
    # re-introduced one level up (user-reported, same element class). Cap the
    # element's consensus at the deepest level its own per-tool classes
    # corroborate: the depth to which >=2 voting tools' element-level classes
    # follow the consensus path (a lone informative tool keeps full depth --
    # sole assertion is labelled as such downstream). A voting tool here is
    # one in class_mask. With vote_mask, a tandem finder that resolve_agreement
    # had left out as out of scope still counted as a second voter, and an
    # LTR element called by one TE tool was cut back to bare `repeat`.
    reg = _REGISTRY
    if reg is not None:
        cons_ids = out.consensus_id.to_numpy()
        cons_depth = reg.depth[cons_ids]
        maxd = reg.prefix_at.shape[1]
        vm_out = out.class_mask.to_numpy()
        cls_mat, vote_rows = [], []
        for t, b in _TOOL_BITS.items():
            if f"cls_{t}" in out:
                cls_mat.append(out[f"cls_{t}"].to_numpy())
                vote_rows.append(((vm_out >> b) & 1).astype(bool))
        if cls_mat:
            cls_mat = np.stack(cls_mat)            # (T, n)
            vote_rows = np.stack(vote_rows)        # (T, n)
            informative = vote_rows & (cls_mat > 0)
            n_inf_el = informative.sum(axis=0)
            # common-prefix depth of each tool's class with the consensus
            common = np.zeros(cls_mat.shape, dtype=np.int8)
            for d in range(maxd):
                ok = (informative
                      & (reg.depth[cls_mat] > d) & (cons_depth[None, :] > d)
                      & (reg.prefix_at[cls_mat, d] == reg.prefix_at[cons_ids, d][None, :]))
                common += ok & (common == d)
            # depth backed by >=2 voters: second-largest common depth
            part = np.partition(common, common.shape[0] - 2, axis=0)
            second = part[common.shape[0] - 2] if common.shape[0] >= 2 else common[0]
            corrob = np.where(n_inf_el >= 2, second, cons_depth).astype(np.int8)
            capped2 = np.minimum(out.agree_depth.to_numpy(), corrob)
            need2 = capped2 < out.agree_depth.to_numpy()
            if need2.any():
                cp2 = out.consensus_path.to_numpy().copy()
                cp2[need2] = [":".join(p.split(":")[:d]) if d > 0 else "repeat"
                              for p, d in zip(cp2[need2], capped2[need2])]
                out["consensus_path"] = cp2
                out["consensus_id"] = [registry_index_lookup(p)
                                       for p in out.consensus_path.to_numpy()]
                out["agree_depth"] = capped2

    # Per-tool coverage fraction of the merged element. A tool "supporting" an
    # element may cover 100% of its bases or 20% of them; the mask union that
    # builds `supportingTools` cannot tell those apart, and a user comparing
    # the summary against the per-tool tracks sees the difference immediately
    # (user-reported on a real element: EDTA end-to-end, WindowMasker four
    # slivers totalling 21%, both listed as "2/4 tools" support).
    lens_arr = lens.astype(np.float64)
    m_all = seg["mask"].to_numpy()
    tool_bits = {c[4:]: None for c in seg.columns if c.startswith("cls_")}
    for i_t, t in enumerate(tool_bits):
        covered = ((m_all >> _TOOL_BITS[t]) & 1) * lens_arr
        tmp2 = pd.DataFrame({"g": gid, "c": covered})
        out[f"cov_{t}"] = (tmp2.groupby("g", sort=False).c.sum().to_numpy()
                           / np.maximum(out._wsum.to_numpy(), 1))
    return out.drop(columns=["_wsum"])


# Set by merge_for_display's caller; a module-level hook keeps the registry out
# of the merge signature while still allowing depth-aware per-tool aggregation.
_REGISTRY = None


def registry_depth_lookup(cls_ids):
    if _REGISTRY is None:
        return np.zeros(len(cls_ids), dtype=np.int8)
    return _REGISTRY.depth[cls_ids]


def registry_index_lookup(path: str) -> int:
    if _REGISTRY is None:
        return 0
    return _REGISTRY.index.get(path, 0)


def set_registry(registry):
    global _REGISTRY
    _REGISTRY = registry


# Tool-id -> bit position, set alongside the registry; needed by
# merge_for_display to compute per-tool coverage fractions from the mask.
_TOOL_BITS: dict = {}


def set_tool_bits(bits: dict):
    global _TOOL_BITS
    _TOOL_BITS = dict(bits)


def core_runs(seg: pd.DataFrame, elements: pd.DataFrame, sliver_bp: int = 20) -> tuple[np.ndarray, np.ndarray]:
    """Longest contiguous full-support run inside each element.

    This is the thick core: the stretch where every eligible tool agrees a
    repeat is present. Where no such run exists the core is empty and kent
    renders an unfilled outline.
    """
    seg = seg.sort_values(["chrom", "chromStart"], kind="stable").reset_index(drop=True)
    gid = _element_groups(seg, sliver_bp)
    full = seg.support_frac.to_numpy() >= 0.999
    s = seg.chromStart.to_numpy(); e = seg.chromEnd.to_numpy()
    n_el = len(elements)
    best_s = np.zeros(n_el, dtype=np.int64); best_e = np.zeros(n_el, dtype=np.int64)
    cur_s = cur_e = -1; cur_g = -1
    for i in range(len(seg)):
        gi = gid[i]
        if not full[i]:
            cur_s = cur_e = -1
            continue
        if cur_e == s[i] and cur_g == gi:
            cur_e = e[i]
        else:
            cur_s, cur_e, cur_g = s[i], e[i], gi
        if cur_e - cur_s > best_e[gi] - best_s[gi]:
            best_s[gi], best_e[gi] = cur_s, cur_e
    # Empty core -> thickStart == thickEnd == chromStart (unfilled outline)
    empty = best_e <= best_s
    best_s[empty] = elements.chromStart.to_numpy()[empty]
    best_e[empty] = elements.chromStart.to_numpy()[empty]
    return best_s, best_e


def build_summary_bed(seg: pd.DataFrame, tools, registry, palette,
                      min_len: int = 1, thick=None) -> pd.DataFrame:
    """Produce the BED12+11 summary table, ready for bedToBigBed.

    ``seg`` is the ELEMENT table from :func:`merge_for_display`; ``thick`` is the
    ``(start, end)`` pair from :func:`core_runs`.
    """
    keep = (seg.chromEnd - seg.chromStart) >= min_len
    if thick is not None:
        thick = (thick[0][keep.to_numpy()], thick[1][keep.to_numpy()])
    seg = seg[keep].copy()
    paths = np.array(registry.paths, dtype=object)
    tool_ids = [t.tool_id for t in tools]
    bits = {t.tool_id: t.bit for t in tools}

    cons = seg.consensus_path.to_numpy()
    # Colour: conflict at class level or above overrides the class colour, so a
    # Class I / Class II disagreement is visible without opening the mouseover.
    severe = (seg.conflict_depth.to_numpy() >= 0) & (seg.conflict_depth.to_numpy() <= 2)
    rgb = np.array([palette.color_for(p) for p in cons], dtype=object)
    rgb[severe] = CONFLICT_RGB

    short = np.array([palette.label_for(p) for p in cons], dtype=object)
    ad = seg.agree_depth.to_numpy()
    cd = seg.conflict_depth.to_numpy()
    # A feature where every tool classified but they disagree is NOT
    # "unclassified" -- that word means no tool ventured a class. Naming the
    # disputed case correctly is the difference between "nobody knows" and
    # "the tools contradict each other", which is the more interesting result.
    disputed = np.array([s.startswith("Repeat (unclassified)") for s in short]) & (cd >= 0)
    short = np.where(disputed, "Class disputed", short)

    def mask_names(m):
        return ",".join(t for t in tool_ids if m >> bits[t] & 1) or "none"

    umask, uinv = np.unique(seg["mask"].to_numpy(), return_inverse=True)
    mask_str = np.array([mask_names(m) for m in umask], dtype=object)[uinv]
    uelig, einv = np.unique(seg.eligible_mask.to_numpy(), return_inverse=True)
    elig_str = np.array([mask_names(m) for m in uelig], dtype=object)[einv]

    # Per-tool classification string for the mouseover: the whole point of the
    # summary track is that hovering tells you WHY the consensus is what it is.
    # Alongside it, count the tools whose classification BACKS the displayed
    # class: the name field reports {class} {n_backing}/{n_detecting}, so
    # "DNA 3/3" can no longer mean "one tool said DNA and two said Unknown" --
    # and "LINE 5/5" cannot count a tool that called the locus a satellite.
    # Compatibility is token-wise path prefix in either direction (a tool
    # asserting LINE:R2 backs a consensus of LINE; plain string startswith
    # would let ClassII match a ClassI consensus). When the consensus is bare
    # "repeat" (unclassified or disputed), the count falls back to every
    # non-advisory classifying tool, so "Class disputed 2/3" reads as
    # "two classifiers dispute, out of three detectors".
    def _backs(tool_path, cons_path):
        if not tool_path or tool_path == "repeat":
            return False
        if cons_path in ("repeat", ""):
            return True   # unclassified/disputed: count any real classification
        return (tool_path == cons_path
                or tool_path.startswith(cons_path + ":")
                or cons_path.startswith(tool_path + ":"))

    per_tool = []
    n_classify = np.zeros(len(seg), dtype=np.int8)
    classifiers = []
    cls_arrays = {t: seg[f"cls_{t}"].to_numpy() for t in tool_ids if f"cls_{t}" in seg}
    m_arr = seg["mask"].to_numpy()
    v_arr = seg.vote_mask.to_numpy()
    c_arr = seg.class_mask.to_numpy()
    for i in range(len(seg)):
        parts = []
        cls_tools = []
        for t in tool_ids:
            if not (m_arr[i] >> bits[t] & 1):
                continue
            cid = cls_arrays.get(t, np.zeros(1, dtype=int))[i] if t in cls_arrays else 0
            lab = paths[cid] if cid else "no class"
            if not (v_arr[i] >> bits[t] & 1):
                lab += " (advisory)"
            elif cid and not (c_arr[i] >> bits[t] & 1):
                lab += " (outside scope)"
            elif cid and _backs(paths[cid], cons[i]):
                cls_tools.append(t)
            parts.append(f"{t}={lab}")
        per_tool.append("; ".join(parts) if parts else "none")
        n_classify[i] = len(cls_tools)
        classifiers.append(cls_tools)

    div = seg.mean_div.to_numpy()
    div_str = np.where(np.isnan(div), "not reported",
                       np.char.add(np.round(div, 1).astype(str), "%"))

    ev = np.where(seg.struct_mask.to_numpy() > 0, "structural + homology", "homology")

    # The denominator is "restricted" only relative to the tools that actually
    # RAN. fastLTR has not run, so comparing against len(tool_ids) flagged
    # essentially every feature and made the flag meaningless.
    n_ran = sum(1 for t in tools if getattr(t, "ran", True))
    ns = seg.n_support.to_numpy(); ne = seg.n_eligible.to_numpy()
    flags = []
    for i in range(len(seg)):
        f = []
        if ns[i] == 1:
            f.append("single-tool")
        if 0 <= cd[i] <= 2:
            f.append("class conflict")
        if ad[i] <= 1:
            f.append("unclassified")
        if ne[i] < n_ran:
            f.append(f"only {ne[i]} of {n_ran} tools can call this class")
        flags.append(",".join(f) if f else "none")

    if thick is None:
        ts = te = seg.chromStart.to_numpy()
    else:
        ts, te = thick
    n = len(seg)
    lens = seg.chromEnd.to_numpy() - seg.chromStart.to_numpy()
    bed = pd.DataFrame({
        "chrom": seg.chrom.to_numpy(),
        "chromStart": seg.chromStart.to_numpy(),
        "chromEnd": seg.chromEnd.to_numpy(),
        # {class} {n_classifying}/{n_detecting}: the numerator counts tools that
        # asserted a class (beyond bare "repeat"), the denominator tools that
        # detected the repeat at all. Existence support n/eligible stays in the
        # mouseover and the repeatSupport track. Previously the name showed
        # n_support/n_eligible, so "DNA 3/3" could mean one DNA vote plus two
        # Unknowns -- the natural reading of the label was false.
        "name": [f"{s} {int(a)}/{int(b)}" for s, a, b in
                 zip(short, n_classify, seg.n_support.to_numpy())],
        "score": np.clip((seg.support_frac.to_numpy() * 1000).round(), 0, 1000).astype(int),
        "strand": ".",
        "thickStart": ts,
        "thickEnd": te,
        "itemRgb": rgb,
        "blockCount": 1,
        "blockSizes": lens,
        "chromStarts": 0,
        "consensusClass": cons,
        "nSupport": seg.n_support.to_numpy(),
        "nEligible": seg.n_eligible.to_numpy(),
        "nClassify": n_classify,
        "supportingTools": mask_str,
        "agreement": [LEVEL_NAMES.get(int(x), str(x)) for x in ad],
        "conflict": ["none" if x < 0 else LEVEL_NAMES.get(int(x) + 1, str(x)) for x in cd],
        "perToolClass": per_tool,
        "meanDivergence": div_str,
        "evidence": ev,
        "flags": flags,
    })
    # ---- composed mouseOver -------------------------------------------------
    # UCSC shows ONE line on hover. The ordering answers the user's questions in
    # priority order: what is it, how many tools agree it is there, how deeply
    # they agree on what it is, and whether anything is wrong with the call.
    lab = [palette.label_for(c) for c in seg.consensus_path.to_numpy()]
    ns = seg.n_support.to_numpy(); ne = seg.n_eligible.to_numpy()
    agr = bed.agreement.to_numpy(); cfl = bed.conflict.to_numpy()
    st = bed.supportingTools.to_numpy(); dv = bed.meanDivergence.to_numpy()
    core = (bed.thickEnd.to_numpy() - bed.thickStart.to_numpy())
    span = (bed.chromEnd.to_numpy() - bed.chromStart.to_numpy())
    # Per-tool coverage of the element, so "supports" cannot read as
    # "spans": a tool covering 21% of the element in slivers and a tool
    # covering 100% both appear in supportingTools, and the difference is
    # exactly what a user comparing against the per-tool tracks sees.
    # Annotate each tool with its coverage %, omitting ">95%" as the
    # uninteresting common case: (edta, windowmasker 21%).
    cov_cols = {c[4:]: seg[c].to_numpy() for c in seg.columns if c.startswith("cov_")}
    def _tools_with_cov(i, names):
        out = []
        for t in names.split(","):
            f = cov_cols.get(t, None)
            v = float(f[i]) if f is not None else 1.0
            out.append(t if v > 0.95 else f"{t} {max(1, round(100 * v))}%")
        return ",".join(out)
    names = bed.name.to_numpy()
    mouse = []
    for i in range(len(seg)):
        # "unclassified" means no tool said anything; when tools DID classify
        # but disagree, say so -- the two are very different states.
        name_i = lab[i]
        if name_i.startswith("Repeat (unclassified)") and cfl[i] != "none":
            name_i = "Class disputed"
        st_i = _tools_with_cov(i, st[i]) if st[i] != "none" else st[i]
        # Open by REPRODUCING the item label, then spell out both fractions in
        # words. The label is {class} {classifiers}/{detectors}; the hover
        # previously opened with a DIFFERENT fraction (detectors/eligible), so
        # "DNA 4/5" hovered as "DNA | 5/10 tools" -- two unexplained ratios
        # side by side (user-reported). One label, each number named.
        nc = int(n_classify[i])
        if not nc:
            _tw = "tool" if ns[i] == 1 else f"all {ns[i]} detecting tools"
            head = (f"{names[i]}: unclassified by the detecting {_tw}"
                    if ns[i] == 1 else f"{names[i]}: unclassified by {_tw}")
        elif name_i == "Class disputed":
            head = (f"{names[i]}: {nc} of {ns[i]} detecting tools assert a "
                    f"class, and they disagree")
        else:
            head = f"{names[i]}: {nc} of {ns[i]} detecting tools classify it {name_i}"
        parts = [head,
                 f"detected by {ns[i]}/{ne[i]} eligible tools ({st_i})"]
        # who actually asserted the class, when fewer than everyone did; and
        # never say "agree" on the word of a single classifier. The head
        # already covers the zero-classifier case in words.
        if 0 < n_classify[i] < ns[i]:
            parts.append(f"classified by {','.join(classifiers[i])} only")
        if n_classify[i] >= 2:
            parts.append(f"agree to {agr[i]}" if agr[i] != "none"
                         else "no classification agreement")
        elif n_classify[i] == 1:
            parts.append(f"sole assertion at {agr[i]}" if agr[i] != "none"
                         else "sole assertion")
        if cfl[i] != "none":
            parts.append(f"CONFLICT at {cfl[i]}")
        if core[i] > 0:
            parts.append(f"core {core[i]}/{span[i]} bp")
        else:
            parts.append("no stretch where all eligible tools overlap")
        if dv[i] != "not reported":
            parts.append(f"div {dv[i]}")
        mouse.append(" | ".join(parts))
    bed["mouseOver"] = mouse

    return bed


# --------------------------------------------------------------------------
# Segment design: one feature per change of the supporting-tool set
# --------------------------------------------------------------------------

# autoSql for the segment tracks. Field order must match build_segment_bed.
SEGMENT_AS = """table repeatSegments
"Multi-tool repeat support, one feature per change of the supporting-tool set"
    (
    string  chrom;          "Reference sequence chromosome or scaffold"
    uint    chromStart;     "Start position in chromosome"
    uint    chromEnd;       "End position in chromosome"
    string  name;           "Number of tools calling a repeat here"
    uint    score;          "Supporting tools as a fraction of the lane's tools x1000"
    char[1] strand;         "Always ."
    uint    thickStart;     "Same as chromStart"
    uint    thickEnd;       "Same as chromEnd"
    uint    reserved;       "RGB colour by consensus class, lighter for fewer tools"
    uint    nSupport;       "Number of distinct tools calling a repeat here"
    uint    nEligible;      "Number of the lane's tools able to call this class"
    lstring supportingTools; "Which tools call a repeat here"
    lstring perToolClass;   "Classification from each supporting tool"
    string  consensusClass; "Classification the supporting tools share (full path)"
    string  agreement;      "Deepest level of classification agreement"
    string  conflict;       "Level at which tools first disagree, if any"
    string  meanDivergence; "Mean divergence from family consensus (%)"
    lstring mouseOver;      "Composed hover summary"
    )
"""

SEGMENT_SPLITS = ("mask+colour", "mask", "mask+class")


def short_class(path: str) -> str:
    """Compact label for a canonical path: `repeat:TE:ClassI:LTR:Gypsy` ->
    `LTR/Gypsy`, `repeat:tandem:satellite` -> `tandem/satellite`.

    `repeat`, `TE` and the ClassI/ClassII token are dropped when a deeper
    token follows them. A bare `repeat` returns an empty string.
    """
    parts = [x for x in (path or "").split(":") if x]
    if parts[:1] == ["repeat"]:
        parts = parts[1:]
    if parts[:1] == ["TE"] and len(parts) > 1:
        parts = parts[1:]
        if parts[0] in ("ClassI", "ClassII") and len(parts) > 1:
            parts = parts[1:]
    return "/".join(parts)


def _base_rgb(consensus_path, conflict_depth, palette) -> np.ndarray:
    """Unshaded display colour: the class colour of the consensus path, or
    the conflict colour where tools disagree at class level or above."""
    uniq, inv = np.unique(np.asarray(consensus_path).astype(str), return_inverse=True)
    rgb = np.array([palette.color_for(p) for p in uniq], dtype=object)[inv]
    cd = np.asarray(conflict_depth)
    rgb[(cd >= 0) & (cd <= 2)] = CONFLICT_RGB
    return rgb


def coalesce_by_mask(seg: pd.DataFrame, tools, registry,
                     mode: str = "mask+colour", palette=None,
                     sliver_bp: int = 20) -> pd.DataFrame:
    """Merge adjacent segments that share one supporting-tool set.

    ``segment_all`` also cuts where a tool's class, vote or evidence changes.
    Three modes decide which of those cuts survive:

      mask+colour  adjacent rows (same chrom, end == next start) merge when
                   they have the same ``mask`` and the same display colour,
                   so a segment has one tool set and one class colour
      mask         adjacent rows merge on ``mask`` alone; the colour is then
                   that of the classification the sub-runs share
      mask+class   every row of *seg* is kept and only reshaped

    ``base_rgb`` is the unshaded colour of each output row. A run made only
    of class conflicts that the element track absorbs (see
    :func:`absorbed_conflicts`) keeps its boundaries, its conflict fields and
    its hover, and is drawn in the colour of the segment it is attached to
    and not in the conflict colour. ``absorbed`` marks those runs. In
    mask+colour mode such a run never merges into its neighbour and never
    into a conflict that stays black, so a black segment always lies inside
    a black element.

    Inside a merged run:
      agree_depth     minimum over the sub-runs, lowered further to the depth
                      of the classification the sub-runs have in common (two
                      sub-runs agreeing on Gypsy and on Copia share only LTR)
      conflict_depth  shallowest conflict present, -1 if none
      consensus_path  the shared classification, cut to agree_depth
      n_eligible      length-weighted mode
      mean_div        length-weighted mean of the sub-runs that have a value
      lab_<tool>      the tool's distinct classes in genomic order, joined
                      with " > "; empty where the tool is absent

    Two more bitmasks record which tools the agreement statement counts.
    ``counted_mask`` holds the tools whose class vote entered the consensus.
    ``gated_mask`` holds the tools ``resolve_agreement`` left out: the locus
    lies outside the tool's declared scope, or the class it asserts does.
    Both come from the ``class_mask`` column of *seg*.
    """
    if mode not in SEGMENT_SPLITS:
        raise ValueError(f"segment split must be one of {SEGMENT_SPLITS}, got {mode!r}")
    tools = list(tools)
    _need_class_mask(seg)
    seg = seg.sort_values(["chrom", "chromStart"], kind="stable").reset_index(drop=True)
    n = len(seg)
    cols = (["chrom", "chromStart", "chromEnd", "mask", "n_support", "n_eligible",
             "agree_depth", "conflict_depth", "consensus_path", "mean_div",
             "base_rgb", "absorbed", "counted_mask", "gated_mask"]
            + [f"lab_{t.tool_id}" for t in tools])
    if palette is None:
        raise ValueError("coalesce_by_mask needs the palette to colour segments")
    if n == 0:
        return pd.DataFrame(columns=cols)

    chrom = seg.chrom.to_numpy()
    s = seg.chromStart.to_numpy(); e = seg.chromEnd.to_numpy()
    mask = seg["mask"].to_numpy()
    row_rgb = _base_rgb(seg.consensus_path.to_numpy(),
                        seg.conflict_depth.to_numpy(), palette)
    row_absorbed, src_idx = absorbed_conflicts(seg, sliver_bp)
    src_rgb = row_rgb[src_idx]
    row_absorbed &= src_rgb != CONFLICT_RGB
    new = np.ones(n, dtype=bool)
    if mode in ("mask", "mask+colour"):
        same = ((chrom[1:] == chrom[:-1]) & (s[1:] == e[:-1]) &
                (mask[1:] == mask[:-1]))
        if mode == "mask+colour":
            # An absorbed conflict and a conflict that stays black are drawn
            # in different colours, so the run is cut between them.
            same &= ((row_rgb[1:] == row_rgb[:-1]) &
                     (row_absorbed[1:] == row_absorbed[:-1]))
        new[1:] = ~same
    starts = np.flatnonzero(new)
    last = np.append(starts[1:], n) - 1
    gid = np.cumsum(new) - 1
    lens = (e - s).astype(np.int64)

    ad = seg.agree_depth.to_numpy().astype(np.int64)
    cd = seg.conflict_depth.to_numpy().astype(np.int64)
    cons = seg.consensus_id.to_numpy()
    depth = registry.depth.astype(np.int64)
    maxd = registry.max_depth

    agree = np.minimum.reduceat(ad, starts)
    cd_min = np.minimum.reduceat(np.where(cd < 0, 127, cd), starts)
    conflict = np.where(cd_min == 127, -1, cd_min)

    # Depth to which the sub-runs' consensus paths coincide.
    common = np.zeros(len(starts), dtype=np.int64)
    live = np.ones(len(starts), dtype=bool)
    cons_depth_min = np.minimum.reduceat(depth[cons], starts)
    for d in range(maxd):
        pref = registry.prefix_at[cons, d]
        same = np.minimum.reduceat(pref, starts) == np.maximum.reduceat(pref, starts)
        live &= same & (cons_depth_min > d)
        common += live
    agree = np.minimum(agree, common)
    first_cons = cons[starts]
    cons_out = np.where(agree > 0,
                        registry.prefix_at[first_cons, np.maximum(agree, 1) - 1], 0)
    paths = np.array(registry.paths, dtype=object)

    div = seg.mean_div.to_numpy()
    has = ~np.isnan(div)
    dsum = np.add.reduceat(np.where(has, div * lens, 0.0), starts)
    dn = np.add.reduceat(np.where(has, lens, 0), starts)

    out = pd.DataFrame({
        "chrom": chrom[starts],
        "chromStart": s[starts],
        "chromEnd": e[last],
        "mask": mask[starts],
        "n_support": seg.n_support.to_numpy()[starts].astype(np.int64),
        "n_eligible": (_weighted_mode(gid, seg.n_eligible.to_numpy(), lens)
                       .astype(np.int64)),
        "agree_depth": agree,
        "conflict_depth": conflict,
        "consensus_path": paths[cons_out],
        "mean_div": np.where(dn > 0, dsum / np.maximum(dn, 1), np.nan),
    })
    # With mask+colour every sub-run has the run's colour, so the first one
    # gives it. Two paths of one colour can share only a shallower, differently
    # coloured prefix (LTR and PLE are both blue, ClassI is grey), which is why
    # the colour is not recomputed from the shared consensus here.
    out["base_rgb"] = (row_rgb[starts] if mode != "mask" else
                       _base_rgb(out.consensus_path.to_numpy(), conflict, palette))
    absorbed = np.minimum.reduceat(row_absorbed.astype(np.uint8), starts) > 0
    out["absorbed"] = absorbed
    out.loc[absorbed, "base_rgb"] = src_rgb[starts][absorbed]

    vote = seg.vote_mask.to_numpy()
    class_mask = seg.class_mask.to_numpy()
    labels = np.array([short_class(p) or "no class" for p in registry.paths],
                      dtype=object)
    counted = np.zeros(len(starts), dtype=np.uint16)
    gated = np.zeros(len(starts), dtype=np.uint16)
    grp_mask = mask[starts]
    for t in tools:
        col = f"cls_{t.tool_id}"
        cls = (seg[col].to_numpy() if col in seg
               else np.zeros(n, dtype=np.int32))
        present = (mask >> t.bit & 1).astype(bool)
        voting = (vote >> t.bit & 1).astype(bool)
        asserted = present & voting & (cls > 0)
        in_vote = (class_mask >> t.bit & 1).astype(bool)
        is_counted = np.maximum.reduceat(
            (asserted & in_vote).astype(np.uint8), starts) > 0
        is_gated = np.maximum.reduceat(
            (asserted & ~in_vote).astype(np.uint8), starts) > 0
        is_gated &= ~is_counted
        counted |= (is_counted.astype(np.uint16) << t.bit)
        gated |= (is_gated.astype(np.uint16) << t.bit)

        # Label key: class id plus an advisory flag (class asserted, vote not
        # counted because the tool contradicts itself or flagged the call "?").
        advisory = present & ~voting & (cls > 0)
        key = cls.astype(np.int64) * 2 + advisory
        kmin = np.minimum.reduceat(key, starts)
        kmax = np.maximum.reduceat(key, starts)
        lab = labels[kmin // 2].copy()
        adv = (kmin % 2).astype(bool)
        lab[adv] = lab[adv] + " (advisory)"
        for g in np.flatnonzero(kmin != kmax):
            ks = key[starts[g]:last[g] + 1]
            lab[g] = " > ".join(
                labels[k // 2] + (" (advisory)" if k % 2 else "")
                for k in dict.fromkeys(ks.tolist()))
        lab[~(grp_mask >> t.bit & 1).astype(bool)] = ""
        out[f"lab_{t.tool_id}"] = lab
    out["counted_mask"] = counted
    out["gated_mask"] = gated
    return out[cols]


def build_segment_bed(runs: pd.DataFrame, lane, tools, ramp) -> pd.DataFrame:
    """BED9+9 table of the segment design for one lane.

    ``runs`` comes from :func:`coalesce_by_mask`; ``tools`` is the lane's
    ToolSet restricted to the tools that ran. The feature name is the number
    of supporting tools. The colour is ``base_rgb`` (the consensus class
    colour of the element tracks) mixed with white according to the same
    number (*ramp*), so both designs use one colour per class. The conflict
    colour is never shaded. A run flagged ``absorbed`` has the colour of its
    neighbour and a hover that still states the disagreement.
    A 1-tool segment is drawn at full height and nothing is filtered.
    """
    tools = list(tools)
    cols = ["chrom", "chromStart", "chromEnd", "name", "score", "strand",
            "thickStart", "thickEnd", "itemRgb", "nSupport", "nEligible",
            "supportingTools", "perToolClass", "consensusClass", "agreement",
            "conflict", "meanDivergence", "mouseOver"]
    n = len(runs)
    if n == 0:
        return pd.DataFrame(columns=cols)
    n_ran = max(1, len(tools))
    ns = runs.n_support.to_numpy().astype(int)
    ne = runs.n_eligible.to_numpy().astype(int)
    mask = runs["mask"].to_numpy()
    counted = runs.counted_mask.to_numpy()
    gated = runs.gated_mask.to_numpy()
    ad = runs.agree_depth.to_numpy()
    cd = runs.conflict_depth.to_numpy()

    def join(acc, piece, sep):
        both = (acc != "") & (piece != "")
        return np.where(both, acc + sep + piece, acc + piece)

    empty = np.full(n, "", dtype=object)
    supporting, per_tool, gated_names, single = (empty.copy() for _ in range(4))
    n_counted = np.zeros(n, dtype=int)
    for t in tools:
        n_counted += (counted >> t.bit & 1).astype(int)
    for t in tools:
        here = (mask >> t.bit & 1).astype(bool)
        lab = runs[f"lab_{t.tool_id}"].to_numpy().astype(object)
        supporting = join(supporting, np.where(here, t.tool_id, ""), ",")
        per_tool = join(per_tool, np.where(here, f"{t.tool_id}:" + lab, ""), ", ")
        gated_names = join(gated_names,
                           np.where((gated >> t.bit & 1).astype(bool), t.tool_id, ""),
                           ",")
        only = (counted >> t.bit & 1).astype(bool) & (n_counted == 1)
        single = np.where(only, f"{t.tool_id}: " + lab, single)

    agreement = np.array([LEVEL_NAMES.get(int(x), str(x)) for x in ad], dtype=object)
    conflict = np.array(["none" if x < 0 else LEVEL_NAMES.get(int(x) + 1, str(x))
                         for x in cd], dtype=object)
    lens_str = (runs.chromEnd.to_numpy() - runs.chromStart.to_numpy()).astype(str)
    absorbed = (runs.absorbed.to_numpy().astype(bool) if "absorbed" in runs
                else np.zeros(n, dtype=bool))
    # The hover of an absorbed conflict keeps the statement of the conflict
    # and adds why the segment is not black.
    disagree = np.where(absorbed,
                        "disagree at " + conflict + " over " + lens_str.astype(object)
                        + " bp (coloured as the adjoining segment)",
                        "disagree at " + conflict)
    clause = np.where(
        cd >= 0, disagree,
        np.where(n_counted >= 2, "agree to " + agreement,
                 np.where(n_counted == 1, "single classification (" + single + ")",
                          "unclassified")))
    # A tool whose class was set aside as out of scope is named, so the hover
    # never reports agreement while silently dropping a differing call.
    clause = np.where(gated_names != "",
                      clause + "; not counted, outside scope: " + gated_names,
                      clause)

    div = runs.mean_div.to_numpy()
    div_str = np.where(np.isnan(div), "not reported",
                       np.char.add(np.round(div, 1).astype(str), "%")).astype(object)
    head = (ns.astype(str).astype(object) + " of " + ne.astype(str).astype(object)
            + f" eligible {lane.scope_phrase} · " + clause)
    mouse = head + " | " + per_tool
    mouse = np.where(div_str != "not reported", mouse + " | div " + div_str, mouse)

    combo = pd.DataFrame({"c": runs.base_rgb.to_numpy().astype(str), "n": ns})
    codes, uniq = pd.factorize(pd.MultiIndex.from_frame(combo))
    item_rgb = np.array(
        [c if c == CONFLICT_RGB else ramp.color_for(c, int(k)) for c, k in uniq],
        dtype=object)[codes]

    start = runs.chromStart.to_numpy(); end = runs.chromEnd.to_numpy()
    return pd.DataFrame({
        "chrom": runs.chrom.to_numpy(),
        "chromStart": start,
        "chromEnd": end,
        "name": ns.astype(str),
        "score": np.clip(np.round(1000 * ns / n_ran), 0, 1000).astype(int),
        "strand": ".",
        "thickStart": start,
        "thickEnd": end,
        "itemRgb": item_rgb,
        "nSupport": ns,
        "nEligible": ne,
        "supportingTools": supporting,
        "perToolClass": per_tool,
        "consensusClass": runs.consensus_path.to_numpy(),
        "agreement": agreement,
        "conflict": conflict,
        "meanDivergence": div_str,
        "mouseOver": mouse,
    })[cols]


def covered_bp(df: pd.DataFrame) -> int:
    """Bases covered by the union of the intervals in *df*."""
    if len(df) == 0:
        return 0
    d = df[["chrom", "chromStart", "chromEnd"]].sort_values(
        ["chrom", "chromStart"], kind="stable")
    total = 0
    for _, g in d.groupby("chrom", sort=False, observed=True):
        s = g.chromStart.to_numpy(np.int64); e = g.chromEnd.to_numpy(np.int64)
        reach = np.maximum.accumulate(e)
        prev = np.concatenate(([s[0]], reach[:-1]))
        total += int(np.maximum(e - np.maximum(s, prev), 0).sum())
    return total


def check_lane(seg_l: pd.DataFrame, seg_bed: pd.DataFrame, elem_bed: pd.DataFrame,
               tools, split: str = "mask+colour") -> list[str]:
    """Consistency checks on one lane's two tables. Returns error strings.

    1. segments, elements and the lane segmentation cover the same bases
    2. no two adjacent segments share a supporting-tool set (mask mode), or
       a supporting-tool set and a colour (mask+colour mode)
    3. 1 <= nSupport <= nEligible, and nSupport == len(supportingTools), for
       segments; nSupport <= nEligible for elements
    4. supportingTools names only the lane's tools
    """
    errs = []
    want = int((seg_l.chromEnd - seg_l.chromStart).sum()) if len(seg_l) else 0
    for label, bed in (("segments", seg_bed), ("elements", elem_bed)):
        got = int((bed.chromEnd - bed.chromStart).sum()) if len(bed) else 0
        if got != want or covered_bp(bed) != want:
            errs.append(f"{label} cover {got:,} bp (union {covered_bp(bed):,}) "
                        f"but the lane segmentation covers {want:,} bp")
    if len(elem_bed):
        over = (elem_bed.nSupport.to_numpy().astype(int)
                > elem_bed.nEligible.to_numpy().astype(int))
        if over.any():
            errs.append(f"{int(over.sum())} element(s) have nSupport > nEligible")
    if len(seg_bed) == 0:
        return errs
    b = seg_bed.sort_values(["chrom", "chromStart"], kind="stable")
    st = b.supportingTools.to_numpy()
    if split in ("mask", "mask+colour") and len(b) > 1:
        dup = ((b.chrom.to_numpy()[1:] == b.chrom.to_numpy()[:-1]) &
               (b.chromStart.to_numpy()[1:] == b.chromEnd.to_numpy()[:-1]) &
               (st[1:] == st[:-1]))
        if split == "mask+colour":
            # same tools means same count, hence same shade: equal itemRgb
            # is equal class colour
            rgb = b.itemRgb.to_numpy()
            dup &= rgb[1:] == rgb[:-1]
            # An absorbed class conflict is drawn in its neighbour's colour
            # and stays a feature of its own.
            severe = np.isin(b.conflict.to_numpy().astype(str),
                             [LEVEL_NAMES[d] for d in (1, 2, 3)])
            absorbed = severe & (rgb != CONFLICT_RGB)
            dup &= ~(absorbed[1:] | absorbed[:-1])
        if dup.any():
            errs.append(f"{int(dup.sum())} adjacent segment pair(s) share the "
                        "same supportingTools"
                        + (" and colour" if split == "mask+colour" else ""))
    ns = b.nSupport.to_numpy(); ne = b.nEligible.to_numpy()
    if ((ns < 1) | (ns > ne)).any():
        errs.append(f"{int(((ns < 1) | (ns > ne)).sum())} segment(s) violate "
                    "1 <= nSupport <= nEligible")
    uniq, inv = np.unique(st.astype(str), return_inverse=True)
    counts = np.array([len(u.split(",")) for u in uniq])[inv]
    if (counts != ns).any():
        errs.append(f"{int((counts != ns).sum())} segment(s) have nSupport != "
                    "number of supportingTools")
    allowed = {t.tool_id for t in tools}
    foreign = sorted({x for u in uniq for x in u.split(",")} - allowed)
    if foreign:
        errs.append(f"supportingTools names tool(s) outside the lane: {foreign}")
    return errs


def build_signals(seg: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """bedGraph tables for the companion bigWig signal tracks.

    Built from UNMERGED segments so per-base resolution is preserved.
    """
    base = seg[["chrom", "chromStart", "chromEnd"]]
    out = {}
    out["repeatSupport"] = base.assign(value=seg.n_support.to_numpy().astype(float))
    out["repeatSupportFrac"] = base.assign(value=seg.support_frac.to_numpy().round(4))
    d = seg.mean_div.to_numpy()
    ok = ~np.isnan(d)
    out["repeatDivergence"] = base[ok].assign(value=np.round(d[ok], 2))

    return out


def build_divergence_heat(seg: pd.DataFrame, ceiling: float = 40.0) -> pd.DataFrame:
    """BED9 heat rendering of divergence: dark = 0%, fading with divergence.

    The classic RepeatMasker browser display shades elements by divergence
    with young (low-divergence) copies dark; the bigWig histogram inverts
    that intuition. This emits an itemRgb bigBed drawn dense: grey level
    scales linearly from 0 (black) at 0% to 210 at ``ceiling``%%, clamped.
    Adjacent same-grey segments are merged, so item count stays well below
    the segment count. Quantitative values remain in repeatDivergence.bw.
    """
    d = seg.mean_div.to_numpy()
    ok = ~np.isnan(d)
    s = seg[ok]
    grey = np.minimum(d[ok] / ceiling, 1.0)
    grey = np.round(grey * 210).astype(int)
    df = pd.DataFrame({
        "chrom": s.chrom.to_numpy(), "start": s.chromStart.to_numpy(),
        "end": s.chromEnd.to_numpy(), "div": np.round(d[ok], 1), "grey": grey,
    }).sort_values(["chrom", "start"], kind="stable").reset_index(drop=True)
    new = np.ones(len(df), dtype=bool)
    if len(df) > 1:
        new[1:] = ~((df.chrom.to_numpy()[1:] == df.chrom.to_numpy()[:-1]) &
                    (df.start.to_numpy()[1:] == df.end.to_numpy()[:-1]) &
                    (df.grey.to_numpy()[1:] == df.grey.to_numpy()[:-1]))
    gid = np.cumsum(new) - 1
    g = df.groupby(gid, sort=False)
    out = pd.DataFrame({
        "chrom": g.chrom.first(), "chromStart": g.start.min(),
        "chromEnd": g.end.max(),
        "name": [f"{v:.1f}%" for v in g["div"].mean().round(1)],
        "score": 0, "strand": ".",
    })
    out["thickStart"] = out.chromStart
    out["thickEnd"] = out.chromEnd
    gv = g.grey.first().to_numpy()
    out["itemRgb"] = [f"{v},{v},{v}" for v in gv]
    return out.reset_index(drop=True)
