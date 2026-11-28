#!/usr/bin/env python
"""Check and update docs/sphx/workflows.rst and notes.rst against repo notebooks."""

from __future__ import print_function

import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

TARGETS = [
    (
        "workflows.rst",
        [os.path.join(HERE, "workflows.rst")],
        os.path.join(ROOT, "ImageD11", "nbGui"),
        "nbgui",
        True,
    ),
    (
        "notes.rst + ipf_colors.rst",
        [os.path.join(HERE, "notes.rst"), os.path.join(HERE, "ipf_colors.rst")],
        os.path.join(ROOT, "docs"),
        "notes",
        False,
    ),
]

ENTRY_RE = re.compile(r"<((?:nbgui|notes)/[^>]+)>|^\s+((?:nbgui|notes)/\S+)\s*$")


def find_notebooks(src_dir, prefix, recursive):
    """Return sorted list of <prefix>/<relpath_without_ext> for all notebooks."""
    found = []
    pattern = os.path.join(src_dir, "**", "*.ipynb") if recursive else os.path.join(src_dir, "*.ipynb")
    for src in glob.glob(pattern, recursive=recursive):
        if ".ipynb_checkpoints" in src:
            continue
        rel = os.path.relpath(src, src_dir).replace(os.sep, "/")
        docname = prefix + "/" + os.path.splitext(rel)[0]
        found.append(docname)
    return sorted(found)


def parse_rst(path):
    """Return list of nbgui/... or notes/... docnames referenced in an rst file."""
    listed = []
    with open(path, "r") as f:
        for line in f:
            m = ENTRY_RE.search(line)
            if m:
                docname = m.group(1) or m.group(2)
                if "*" not in docname:
                    listed.append(docname)
    return listed


def append_missing(path, missing):
    """Append any missing notebooks before the hidden toctree."""
    with open(path, "r") as f:
        text = f.read()
    lines = ["", "Unsorted", "========", ""]
    for docname in missing:
        name = os.path.basename(docname)
        lines.append("- :doc:`%s <%s>`" % (name, docname))
    lines.append("")
    block = "\n".join(lines)
    marker = ".. toctree::"
    if marker in text:
        head, tail = text.split(marker, 1)
        new_text = head.rstrip() + "\n" + block + "\n" + marker + tail
    else:
        if not text.endswith("\n"):
            text += "\n"
        new_text = text + block
    with open(path, "w") as f:
        f.write(new_text)


def check_target(label, rst_paths, src_dir, prefix, recursive, check_only):
    all_nbs = find_notebooks(src_dir, prefix, recursive)
    listed = []
    for p in rst_paths:
        listed.extend(parse_rst(p))

    all_set = set(all_nbs)
    listed_set = set(listed)
    missing = [nb for nb in all_nbs if nb not in listed_set]
    stale = [nb for nb in listed if nb not in all_set]

    print("%s: %d on disk, %d in rst" % (label, len(all_nbs), len(listed)))
    if stale:
        print("  Stale in %s (%d): %s" % (label, len(stale), ", ".join(stale)))
    if missing:
        print("  Missing from %s (%d): %s" % (label, len(missing), ", ".join(missing)))
        if not check_only:
            append_missing(rst_paths[0], missing)
            print("  Appended %d missing notebook(s) to %s" % (len(missing), rst_paths[0]))
    return bool(stale) or (check_only and bool(missing))


def main():
    check_only = "--check" in sys.argv
    failed = False
    for label, rst_path, src_dir, prefix, recursive in TARGETS:
        if check_target(label, rst_path, src_dir, prefix, recursive, check_only):
            failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
