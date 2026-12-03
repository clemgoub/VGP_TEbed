"""Which summaries an assembly gets, and which tracks exist under which names.

A summary is the set of summary tracks computed from one tool subset. There
are three kinds. An assembly on which every `core_required` tool ran gets
Core (the core tools only) and, where it differs from Core, Complete (every
tool run). Any other assembly gets one Partial summary (every tool run).

`plan_tracks` is the one place that decides which tracks exist, their names,
their labels and which of them are empty placeholders. The build loop, the
trackDb writer, the documentation writer and the checks read the plan. None
of them tests the layout.

Two layouts hold the same data:

per-assembly  the default. Each directory lists only the tracks it has;
              Complete and Partial tracks carry those words in their names.
uniform       every directory has the same file names and the same
              trackDb.txt. Complete and Partial are both named All, and a
              track with no data on an assembly is a file with zero items.
"""
from __future__ import annotations

import csv
import os
import re
from dataclasses import dataclass, field

COMBINED_LANE = "combined"
LAYOUTS = ("per-assembly", "uniform")
ACCESSION_RE = re.compile(r"^GC[AF]_\d{9}\.\d+$")
CORE_TIERS = ("core_required", "core")

BUILT = "built"
EMPTY = "empty_placeholder"
ABSENT_EQUALS_CORE = "absent_equals_core"
ABSENT_NO_TOOL = "absent_no_tool"
ABSENT_NOT_RUN = "absent_not_run"

TEST_MARK = "<!-- build_kind test -->"


class InputRefused(Exception):
    """An input the build does not accept. cli.build exits non-zero."""


# ---- run table ---------------------------------------------------------------

@dataclass
class Run:
    tool_id: str
    bed: str
    version: str = ""
    run_accession: str = ""
    source_url: str = ""
    source_checksum: str = ""
    converter: str = ""
    same_sequences: str = ""


def load_runs(path: str) -> dict:
    """Read a run table: one row per tool run on the assembly."""
    runs = {}
    base = os.path.dirname(os.path.abspath(path))
    with open(path) as fh:
        rows = csv.DictReader((l for l in fh if not l.startswith("#")),
                              delimiter="\t")
        for r in rows:
            r = {k.strip(): (v or "").strip() for k, v in r.items() if k}
            tid = r.get("tool_id", "")
            if not tid:
                continue
            if tid in runs:
                raise InputRefused(f"{path}: tool '{tid}' has two rows")
            bed = r.get("bed", "")
            if bed and not os.path.isabs(bed) and not os.path.exists(bed):
                bed = os.path.join(base, bed)
            runs[tid] = Run(tid, bed, r.get("version", ""),
                            r.get("run_accession", ""), r.get("source_url", ""),
                            r.get("source_checksum", ""), r.get("converter", ""),
                            r.get("same_sequences", ""))
    return runs


def version_at_least(version: str, minimum: str) -> bool:
    """Compare dotted integer versions. Anything that does not parse is False.

    Strings are not compared as text: "2.0.10" sorts below "2.0.8".
    """
    def parse(v):
        v = (v or "").strip()
        if not re.fullmatch(r"\d+(\.\d+)*", v):
            return None
        return tuple(int(x) for x in v.split("."))
    a, b = parse(version), parse(minimum)
    return a is not None and b is not None and a >= b


def check_versions(tools, runs) -> None:
    for t in tools:
        if t.min_version and t.tool_id in runs:
            v = runs[t.tool_id].version
            if not version_at_least(v, t.min_version):
                raise InputRefused(
                    f"{t.tool_id} version {v!r} is below {t.min_version} or "
                    "cannot be read; this input is not accepted")


def check_sources(tools, runs, sources: dict, assembly: str) -> None:
    """Production rule: every input is declared to come from its repository,
    and was run on this assembly."""
    for tid, run in runs.items():
        t = tools[tid]
        prefixes = sources.get(t.production_source, [])
        if not any(run.source_url.startswith(p) for p in prefixes):
            raise InputRefused(
                f"{tid}: source_url {run.source_url!r} is not under "
                f"{t.production_source} ({', '.join(prefixes) or 'no prefix listed'}). "
                "A tool without a production product is left out of the run table")
        if run.run_accession != assembly and not run.same_sequences:
            raise InputRefused(
                f"{tid}: run_accession {run.run_accession!r} is not {assembly}, "
                "and the row has no same_sequences statement")


# ---- the rule ----------------------------------------------------------------

def core_tools(lane, tools, ran) -> list:
    return [t for t in lane.tools if t in ran and tools[t].tier in CORE_TIERS]


def all_tools(lane, tools, ran) -> list:
    """Tools of a Complete or Partial lane: the lane's tools that ran. A tool
    of tier `none` is in no summary, whatever the lane table says."""
    return [t for t in lane.tools if t in ran and tools[t].tier != "none"]


def decide_summaries(tools, lanes, ran) -> tuple:
    """("core", "complete"), ("core",) or ("partial",)."""
    required = [t.tool_id for t in tools if t.tier == "core_required"]
    if not all(t in ran for t in required):
        return ("partial",)
    differs = any(set(all_tools(l, tools, ran)) != set(core_tools(l, tools, ran))
                  for l in lanes)
    return ("core", "complete") if differs else ("core",)


# ---- the plan ----------------------------------------------------------------

@dataclass
class Track:
    kind: str            # lane | support | frac | div | unique | pertool
    data: str            # core | complete | partial | ext | "" : what fills it
    lane_id: str
    style: str
    track: str           # track name; the file is track + "." + ext
    ext: str
    status: str
    tools: list = field(default_factory=list)   # tools counted in the data
    parent: str = ""
    short_label: str = ""
    long_label: str = ""
    priority: str = ""
    subgroups: str = ""
    reason: str = ""
    color: str = ""

    @property
    def file(self) -> str:
        return f"{self.track}.{self.ext}"

    @property
    def in_hub(self) -> bool:
        return self.status in (BUILT, EMPTY)


@dataclass
class Plan:
    assembly: str
    kind: str                      # "Core + Complete" | "Core" | "Partial"
    summaries: tuple
    layout: str
    build_kind: str                # production | test
    tracks: list
    hover_suffix: str = ""         # appended to segment hovers of All tracks
    view_limit: int = 3            # upper bound of the tool-support scale
    hide_empty: bool = False       # composites carry hideEmptySubtracks
    # {composite name: (shortLabel, longLabel)}, in display order. One
    # composite per summary holds its lanes, divergence and single-tool track.
    composites: dict = field(default_factory=dict)
    same_everywhere: bool = False  # every directory holds the same file names
    not_run: list = field(default_factory=list)
    build: dict = field(default_factory=dict)   # build stamp (buildinfo.py)

    def get(self, kind, data=None, lane_id=None, style=None):
        return [t for t in self.tracks if t.kind == kind
                and (data is None or t.data == data)
                and (lane_id is None or t.lane_id == lane_id)
                and (style is None or t.style == style)]

    def hub_tracks(self):
        return [t for t in self.tracks if t.in_hub]


LANE_WORD = {"": "all"}


def _lane_word(lane) -> str:
    return lane.noun or "all"


def _tool_phrase(lane) -> str:
    return f"{lane.noun} tools" if lane.noun else "tools"


def _per_assembly(tools, lanes, styles, ran, summaries) -> list:
    """Layout P rows: one per possible track of this assembly."""
    T = []
    comb = next(l for l in lanes if l.lane_id == COMBINED_LANE)
    div_ids = {t.tool_id for t in tools if t.divergence_is_consensus}
    for si, s in enumerate(summaries):
        S = s.capitalize()
        for li, lane in enumerate(lanes):
            core = core_tools(lane, tools, ran)
            mine = core if s == "core" else all_tools(lane, tools, ran)
            if not mine:
                status, reason = ABSENT_NO_TOOL, "no tool of this lane ran"
            elif s == "complete" and set(mine) == set(core):
                status = ABSENT_EQUALS_CORE
                reason = f"same tools as Core ({', '.join(core)})"
            else:
                status, reason = BUILT, ""
            extra = [t for t in mine if t not in core]
            if s == "core":
                listed = ", ".join(mine)
                head = (f"Core summary, {'all core tools' if not lane.noun else _tool_phrase(lane)}"
                        f" ({listed})")
            elif s == "complete":
                listed = ", ".join(core) + (" + " + ", ".join(extra) if extra else "")
                head = (f"Complete summary, {'all tools' if not lane.noun else _tool_phrase(lane)}"
                        f" ({listed})")
            else:
                head = (f"Partial summary, {'all tools run' if not lane.noun else _tool_phrase(lane) + ' run'}"
                        f" ({', '.join(mine)})")
            for st in styles:
                if not st.enabled:
                    continue
                tail = ("support per tool-set segment" if st.style_id == "seg"
                        else "adjacent compatible segments merged into elements")
                T.append(Track(
                    "lane", s, lane.lane_id, st.style_id,
                    f"{st.file_prefix}{S}{lane.track_suffix}", "bb", status,
                    mine, st.composite, f"{S}: {_lane_word(lane)}",
                    f"{head}: {tail}", str(si * len(lanes) + li + 1),
                    f"summary={s} lane={lane.lane_id}", reason))
        core = core_tools(comb, tools, ran)
        mine = core if s == "core" else all_tools(comb, tools, ran)
        extra = [t for t in mine if t not in core]
        if not mine:
            status, reason = ABSENT_NO_TOOL, "no tool of the combined lane ran"
        elif s == "complete" and set(mine) == set(core):
            status, reason = ABSENT_EQUALS_CORE, "no extension tool ran"
        else:
            status, reason = BUILT, ""
        # support: the Complete count is drawn as an extension count stacked on Core
        if s == "core":
            T.append(Track("support", "core", COMBINED_LANE, "", "repeatSupportCore",
                           "bw", status, mine, "repeatSupport", "Core tools",
                           "Number of core tools calling a repeat at each base "
                           f"({len(mine)} core tools run)", "1", "", reason,
                           "60,60,160"))
        elif s == "complete":
            T.append(Track("support", "ext", COMBINED_LANE, "", "repeatSupportExt",
                           "bw", status, extra, "repeatSupport", "Extension tools",
                           "Number of extension tools calling a repeat at each "
                           f"base ({len(extra)} extension tools run)", "2", "",
                           reason, "150,150,210"))
        else:
            T.append(Track("support", "partial", COMBINED_LANE, "",
                           "repeatSupportPartial", "bw", status, mine,
                           "repeatSupport", "Tools run",
                           "Number of tools calling a repeat at each base "
                           f"({len(mine)} tools run)", "1", "", reason,
                           "60,60,160"))
        T.append(Track("frac", s, COMBINED_LANE, "", f"repeatSupportFrac{S}", "bw",
                       status, mine, "repeatSupportFrac", f"Fraction: {S}",
                       f"{S} summary: supporting tools as a fraction of the "
                       "tools able to call the class", str(si + 1), "", reason,
                       "60,120,60" if si == 0 else "150,200,150"))
        dv = [t for t in mine if t in div_ids]
        dcore = [t for t in core if t in div_ids]
        if not dv:
            dstatus, dreason = ABSENT_NO_TOOL, "no tool reports consensus divergence"
        elif s == "complete" and set(dv) == set(dcore):
            dstatus = ABSENT_EQUALS_CORE
            dreason = "no extension tool reports consensus divergence"
        else:
            dstatus, dreason = BUILT, ""
        dextra = [t for t in dv if t not in dcore]
        dlist = (", ".join(dv) if s != "complete"
                 else ", ".join(dcore) + (" + " + ", ".join(dextra) if dextra else ""))
        dwho = {"core": "core tools only",
                "complete": "all tools of the Complete summary that report it",
                "partial": "all tools run that report it"}[s]
        T.append(Track("div", s, COMBINED_LANE, "", f"repeatDivergenceHeat{S}", "bb",
                       dstatus, dv, "", f"Diverg.: {S}",
                       f"Divergence from family consensus, {dwho} ({dlist}); "
                       "dark = 0%, light = 40%+", "4" if si == 0 else "4.1", "",
                       dreason))
        uwho = {"core": "exactly one core tool",
                "complete": "exactly one tool of the Complete summary",
                "partial": "exactly one of the tools run"}[s]
        T.append(Track("unique", s, COMBINED_LANE, "", f"toolUnique{S}", "bb", status,
                       mine, "", f"Single: {S}",
                       f"{S} summary: intervals called by {uwho} "
                       "of the combined lane", "6" if si == 0 else "6.1", "",
                       reason))
    for t in tools:
        T.append(Track("pertool", "", "", "", f"repeat_{t.tool_id}", "bb",
                       BUILT if t.tool_id in ran else ABSENT_NOT_RUN,
                       [t.tool_id], "repeatByTool", t.short_label, t.long_label,
                       str(t.priority), "", "" if t.tool_id in ran else "not run",
                       t.color))
    return T


def _uniform(tools, lanes, styles, rows, summaries) -> list:
    """Layout U rows: the same list for every assembly, from the config alone.
    Only `status`, `data`, `tools` and `reason` depend on the assembly."""
    have = {}
    for r in rows:
        if r.kind == "pertool":
            have[("pertool", r.track)] = r
        else:
            slot = "core" if r.data == "core" else "all"
            have[(r.kind, slot, r.lane_id, r.style)] = r

    def fill(new: Track, key) -> Track:
        src = have.get(key)
        if src is not None and src.status == BUILT:
            new.status, new.data, new.tools = BUILT, src.data, src.tools
        else:
            new.status = EMPTY
            new.reason = src.reason if src is not None else (
                "this assembly has no Core summary" if key[1] == "core"
                else "this assembly has one summary, Core")
            if src is not None:
                new.data, new.tools = src.data, src.tools
        return new

    T = []
    comb = next(l for l in lanes if l.lane_id == COMBINED_LANE)
    for si, (slot, S) in enumerate((("core", "Core"), ("all", "All"))):
        for li, lane in enumerate(lanes):
            cfg_core = [t for t in lane.tools if tools[t].tier in CORE_TIERS]
            for st in styles:
                if not st.enabled:
                    continue
                tail = ("support per tool-set segment" if st.style_id == "seg"
                        else "adjacent compatible segments merged into elements")
                if slot == "core":
                    short = f"Core: {_lane_word(lane)}"
                    long_ = (f"Core summary, "
                             f"{'all core tools' if not lane.noun else _tool_phrase(lane)}"
                             f" ({', '.join(cfg_core)}): {tail}. No data where "
                             "the assembly has no Core summary")
                else:
                    short = f"All run: {_lane_word(lane)}"
                    long_ = (f"All {_tool_phrase(lane)} run on this assembly: "
                             f"{tail}. No data where it would equal the Core track")
                T.append(fill(Track(
                    "lane", slot, lane.lane_id, st.style_id,
                    f"{st.file_prefix}{S}{lane.track_suffix}", "bb", EMPTY, [],
                    st.composite, short, long_, str(si * len(lanes) + li + 1),
                    f"summary={slot} lane={lane.lane_id}"),
                    ("lane", slot, lane.lane_id, st.style_id)))
        if slot == "core":
            T.append(fill(Track(
                "support", "core", COMBINED_LANE, "", "repeatSupportCore", "bw",
                EMPTY, [], "repeatSupport", "Core tools",
                "Number of core tools calling a repeat at each base. No data "
                "where the assembly has no Core summary", "1", "", "",
                "60,60,160"), ("support", "core", COMBINED_LANE, "")))
        else:
            T.append(fill(Track(
                "support", "all", COMBINED_LANE, "", "repeatSupportBeyondCore",
                "bw", EMPTY, [], "repeatSupport", "Other tools",
                "Number of calling tools that are not counted in a Core summary "
                "on this assembly, stacked on the core count", "2", "", "",
                "150,150,210"), ("support", "all", COMBINED_LANE, "")))
        T.append(fill(Track(
            "frac", slot, COMBINED_LANE, "", f"repeatSupportFrac{S}", "bw", EMPTY,
            [], "repeatSupportFrac",
            "Fraction: Core" if slot == "core" else "Fraction: All run",
            ("Core summary" if slot == "core" else "All tools run")
            + ": supporting tools as a fraction of the tools able to call the "
            "class" + ("" if slot == "core" else
                       ". No data where it would equal the Core track"),
            str(si + 1), "", "", "60,120,60" if si == 0 else "150,200,150"),
            ("frac", slot, COMBINED_LANE, "")))
        T.append(fill(Track(
            "div", slot, COMBINED_LANE, "", f"repeatDivergenceHeat{S}", "bb", EMPTY,
            [], "repeatDivergence",
            "Diverg.: Core" if slot == "core" else "Diverg.: All run",
            "Divergence from family consensus, core tools only" if slot == "core"
            else "Divergence from family consensus, all tools run that report "
                 "it. No data where it would equal the Core track",
            str(si + 1)), ("div", slot, COMBINED_LANE, "")))
        T.append(fill(Track(
            "unique", slot, COMBINED_LANE, "", f"toolUnique{S}", "bb", EMPTY, [],
            "repeatSingleTool",
            "Single: Core" if slot == "core" else "Single: All run",
            ("Core summary: intervals called by exactly one core tool"
             if slot == "core" else
             "All tools run: intervals called by exactly one of them. No data "
             "where it would equal the Core track")
            , str(si + 1)),
            ("unique", slot, COMBINED_LANE, "")))
    for t in tools:
        src = have[("pertool", f"repeat_{t.tool_id}")]
        if not t.hub_track:
            if src.status == BUILT:
                raise InputRefused(
                    f"{t.tool_id} ran, but config/tools.tsv gives it hub_track=no, "
                    "so the shared trackDb.txt has no stanza for it. Set "
                    "hub_track to yes, or build with --layout per-assembly")
            T.append(Track("pertool", "", "", "", src.track, "bb", ABSENT_NOT_RUN,
                           [t.tool_id], "repeatByTool", t.short_label,
                           t.long_label, str(t.priority), "",
                           "no production product on any assembly", t.color))
            continue
        T.append(Track("pertool", "", "", "", src.track, "bb",
                       BUILT if src.status == BUILT else EMPTY, [t.tool_id],
                       "repeatByTool", t.short_label, t.long_label,
                       str(t.priority), "", src.reason, t.color))
    return T


SUMMARY_COMPOSITES = {
    "Core": ("Core", "VGP Repeats (core)",
             "Core summary: tool support per lane, divergence and single-tool "
             "calls, counting the core tools"),
    "Complete": ("Compl", "VGP Repeats (complete)",
                 "Complete summary: tool support per lane, divergence and "
                 "single-tool calls, counting every tool run"),
    "Partial": ("Part", "VGP Repeats (partial)",
                "Partial summary: tool support per lane, divergence and "
                "single-tool calls, counting every tool run"),
    "All": ("All", "VGP Repeats (all)",
            "All tools run on this assembly: tool support per lane, "
            "divergence and single-tool calls. No data where a track would "
            "equal its Core counterpart"),
}


def _group_by_summary(plan: Plan, styles) -> None:
    """Give every lane, divergence and single-tool track its summary's
    composite as parent, with a label that names the summary and an order
    inside the composite: segment lanes, element lanes, divergence,
    single-tool."""
    style_order = {st.style_id: i for i, st in enumerate(styles)}
    members: dict = {}
    for t in plan.tracks:
        if t.kind not in ("lane", "div", "unique"):
            continue
        S = next(k for k in ("Core", "Complete", "Partial", "All")
                 if k in t.track)
        word = SUMMARY_COMPOSITES[S][0]
        t.parent = f"vgpRepeats{S}"
        if t.kind == "lane":
            lane_word = t.short_label.split(": ", 1)[1]
            t.short_label = f"{word} {t.style}: {lane_word}"
        else:
            t.short_label = f"{word} " + ("divergence" if t.kind == "div"
                                         else "single-tool")
        t.subgroups = ""
        members.setdefault(S, []).append(t)
    for S in ("Core", "Complete", "Partial", "All"):
        rows = members.get(S, [])
        rows.sort(key=lambda t: ({"lane": 0, "div": 1, "unique": 2}[t.kind],
                                 style_order.get(t.style, 0)))
        for i, t in enumerate(rows):
            t.priority = str(i + 1)
        if any(t.in_hub for t in rows):
            plan.composites[f"vgpRepeats{S}"] = SUMMARY_COMPOSITES[S][1:]


def plan_tracks(assembly, tools, lanes, styles, runs, layout="per-assembly",
                build_kind="production") -> Plan:
    """Decide the summaries and every track of one assembly directory."""
    if layout not in LAYOUTS:
        raise ValueError(f"layout must be one of {LAYOUTS}, got {layout!r}")
    if not any(l.lane_id == COMBINED_LANE for l in lanes):
        raise ValueError(f"the lane table has no '{COMBINED_LANE}' lane; the "
                         "support, divergence and single-tool tracks are made "
                         "from it")
    ran = set(runs)
    unknown = sorted(ran - {t.tool_id for t in tools})
    if unknown:
        raise InputRefused(f"tools absent from the tool manifest: {unknown}")
    check_versions(tools, runs)
    summaries = decide_summaries(tools, lanes, ran)
    kind = {("core", "complete"): "Core + Complete", ("core",): "Core",
            ("partial",): "Partial"}[summaries]
    listed = summaries if summaries != ("core",) else ("core", "complete")
    rows = _per_assembly(tools, lanes, styles, ran, listed)
    comb = next(l for l in lanes if l.lane_id == COMBINED_LANE)
    not_run = [t.tool_id for t in tools if t.tool_id not in ran]
    plan = Plan(assembly, kind, summaries, layout, build_kind, rows,
                not_run=not_run)
    if layout == "per-assembly":
        plan.view_limit = max(1, len(all_tools(comb, tools, ran)))
        _group_by_summary(plan, styles)
        return plan
    plan.tracks = _uniform(tools, lanes, styles, rows, summaries)
    plan.view_limit = max(1, len([t for t in comb.tools
                                  if tools[t].hub_track and tools[t].tier != "none"]))
    plan.hide_empty = plan.same_everywhere = True
    _group_by_summary(plan, styles)
    if summaries == ("partial",):
        missing = [t.tool_id for t in tools
                   if t.tier == "core_required" and t.tool_id not in ran]
        plan.hover_suffix = f" | Partial summary: {', '.join(missing)} not run"
    elif summaries == ("core", "complete"):
        plan.hover_suffix = " | Complete summary"
    return plan


PLAN_COLS = ["assembly", "assembly_kind", "layout", "build_kind", "kind", "data",
             "lane", "style", "track", "file", "status", "tools", "reason",
             "hover_suffix"]


def write_plan(plan: Plan, path: str) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(PLAN_COLS) + "\n")
        for t in plan.tracks:
            suffix = (plan.hover_suffix if t.kind == "lane" and t.style == "seg"
                      and t.data in ("complete", "partial") else "")
            fh.write("\t".join([
                plan.assembly, plan.kind, plan.layout, plan.build_kind, t.kind,
                t.data, t.lane_id, t.style, t.track, t.file, t.status,
                ",".join(t.tools), t.reason, suffix.strip()]) + "\n")
