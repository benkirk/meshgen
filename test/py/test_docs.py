"""Tracked markdown: links and back-ticked paths name something here, and no tracked file names a home directory.

The files are git's: tracked, or new and not ignored, so a file is checked before it is staged.
"""
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LINK = re.compile(r"\[[^\]]*\]\(([^)\s]+)\)")
TICKED = re.compile(r"`([\w.-]+(?:/[\w.-]+)+/?)`")
HOME = re.compile(r"(?:^|[^\w.])(?:~/|/(?:Users|home)/)\w")
# A plan names files it intends to create: its links are checked, its back-ticked paths are not.
PLANS = {"docs/PLAN.md", "docs/SPRINT-b4-wall-distance.md", "docs/SPRINT-eikonal.md", "docs/SPRINT-3d.md"}


def repo_files():
    out = subprocess.run(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"], cwd=ROOT,
                         capture_output=True, text=True, check=True).stdout
    return sorted(f for f in set(out.split("\0")) if f and (ROOT / f).is_file())


def prose(name):
    """(line number, line) outside fenced code"""
    fenced = False
    for n, line in enumerate((ROOT / name).read_text(encoding="utf-8").splitlines(), 1):
        if line.lstrip().startswith("```"):
            fenced = not fenced
        elif not fenced:
            yield n, line


def exists(doc, target):
    return (ROOT / target).exists() or ((ROOT / doc).parent / target).exists()


def test_links_resolve():
    bad = []
    for doc in (f for f in repo_files() if f.endswith(".md")):
        for n, line in prose(doc):
            for target in LINK.findall(line):
                path = target.split("#")[0]
                if path and "://" not in target and not ((ROOT / doc).parent / path).exists():
                    bad.append("%s:%d: %s" % (doc, n, target))
    assert not bad, "\n".join(bad)


def test_cited_paths_exist():
    """A back-ticked token is a path if its first part is a directory at the top of the repository."""
    bad = []
    for doc in (f for f in repo_files() if f.endswith(".md") and f not in PLANS):
        for n, line in prose(doc):
            for token in TICKED.findall(line):
                if (ROOT / token.split("/")[0]).is_dir() and not exists(doc, token):
                    bad.append("%s:%d: %s" % (doc, n, token))
    assert not bad, "\n".join(bad)


def test_no_file_names_a_home_directory():
    """The repository will be public: a path under someone's home points at something private."""
    bad = []
    for name in repo_files():
        try:
            text = (ROOT / name).read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        bad += ["%s:%d" % (name, n) for n, line in enumerate(text.splitlines(), 1) if HOME.search(line)]
    assert not bad, "\n".join(bad)
