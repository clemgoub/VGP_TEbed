"""Build stamp: which code and which inputs made an assembly directory.

The stamp is written three times, with the same content: `build_info.json` in
the assembly directory, a "Build" section on the documentation page, and, in
the per-assembly layout, a comment at the top of trackDb.txt. A reader who
reports a problem can quote the commit, and the maintainer can tell whether
the code has changed since.

The commit is read from git in the directory that holds the package. Where
that directory is not a git clone (an installed copy on a cluster), set the
environment variable VGPTRACK_COMMIT to the full hash of the commit that was
installed.
"""
from __future__ import annotations

import json
import os
import subprocess
import time

from . import __version__

REPO_URL = "https://github.com/clemgoub/VGP_TEbed"
FILE = "build_info.json"
ENV_COMMIT = "VGPTRACK_COMMIT"
# Paths whose content decides what a build writes.
CODE_PATHS = ("vgptrack", "config", "scripts")


def _git(repo: str, *args) -> str | None:
    try:
        r = subprocess.run(["git", "-C", repo, *args], capture_output=True,
                           text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    return r.stdout.strip() if r.returncode == 0 else None


def code_version(repo: str | None = None) -> dict:
    """Commit of the code and the files that differ from it.

    `uncommitted` lists modified tracked files under CODE_PATHS and untracked
    files under vgptrack/ and config/. Untracked files of scripts/ are left
    out: converters under development sit there and no build imports them.
    """
    repo = repo or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    commit = _git(repo, "rev-parse", "HEAD")
    if commit is None:
        env = os.environ.get(ENV_COMMIT, "").strip()
        return {"commit": env, "tag": "", "uncommitted": [],
                "source": ENV_COMMIT if env else "unknown"}
    changed = _git(repo, "status", "--porcelain", "--untracked-files=no",
                   "--", *CODE_PATHS) or ""
    new = _git(repo, "status", "--porcelain", "--untracked-files=all",
               "--", "vgptrack", "config") or ""
    lines = changed.splitlines() + [l for l in new.splitlines()
                                    if l.startswith("??")]
    return {"commit": commit,
            "tag": _git(repo, "describe", "--tags", "--exact-match") or "",
            "uncommitted": sorted({l[3:] for l in lines}),
            "source": "git"}


def refuse_reason(code: dict) -> str:
    """Why a production build may not run with this code version, or ''."""
    if not code["commit"]:
        return ("the commit of the code cannot be read: build from a git clone, "
                f"or set {ENV_COMMIT} to the installed commit")
    if code["uncommitted"]:
        return ("the code or config has uncommitted changes, so no commit "
                "describes this build: " + ", ".join(code["uncommitted"]))
    return ""


def make_stamp(p, code: dict, styles, vocab_version: str, runs: dict,
               note: str = "") -> dict:
    return {
        "assembly": p.assembly,
        "built_utc": time.strftime("%Y-%m-%d %H:%M", time.gmtime()),
        "commit": code["commit"],
        "tag": code["tag"],
        "uncommitted_changes": bool(code["uncommitted"]),
        "commit_url": f"{REPO_URL}/commit/{code['commit']}" if code["commit"] else "",
        "vgptrack_version": __version__,
        "build_kind": p.build_kind,
        "summaries": p.kind,
        "layout": p.layout,
        "display_styles": [s.style_id for s in styles if s.enabled],
        "vocabulary": vocab_version,
        "inputs": {tid: {"version": r.version,
                         "source_url": getattr(r, "source_url", ""),
                         "source_checksum": getattr(r, "source_checksum", "")}
                   for tid, r in sorted(runs.items())},
        "note": note,
    }


def one_line(stamp: dict) -> str:
    """The stamp as the line a reader quotes in a report."""
    c = stamp["commit"][:10] or "unknown commit"
    if stamp["tag"]:
        c += f" ({stamp['tag']})"
    if stamp["uncommitted_changes"]:
        c += " + uncommitted changes"
    return (f"{stamp['assembly']}, built {stamp['built_utc']} UTC, code {c}, "
            f"{stamp['build_kind']} build, layout {stamp['layout']}, "
            f"vocabulary {stamp['vocabulary']}")


def write(outdir: str, stamp: dict) -> str:
    path = os.path.join(outdir, FILE)
    with open(path, "w") as fh:
        json.dump(stamp, fh, indent=2)
        fh.write("\n")
    return path


def html(stamp: dict) -> str:
    """The "Build" block of the documentation page."""
    commit = stamp["commit"]
    link = (f'<a href="{stamp["commit_url"]}" target="_blank">{commit[:10]}</a>'
            if commit else "unknown")
    if stamp["tag"]:
        link += f" ({stamp['tag']})"
    if stamp["uncommitted_changes"]:
        link += " plus uncommitted changes"
    note = f"<p>{stamp['note']}</p>\n" if stamp["note"] else ""
    return f"""<h3>Build</h3>
<p>When you report a problem with these tracks, quote this line:</p>
<p><code>{one_line(stamp)}</code></p>
<table class="stdTbl">
<tr><th>Built</th><td>{stamp['built_utc']} UTC</td></tr>
<tr><th>Code</th><td>{link}</td></tr>
<tr><th>Display styles</th><td>{', '.join(stamp['display_styles'])}</td></tr>
</table>
{note}<p>The same information, with the checksum of every input file, is in
<code>{FILE}</code> next to the tracks.</p>
"""
