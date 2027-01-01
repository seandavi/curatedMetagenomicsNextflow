#!/usr/bin/env python3
"""Patch HUMAnN 4.0.0a2 to pass --bmaxdivn to bowtie2-build (issue 25).

Usage: patch_bowtie2_build.py PACKAGE_DIR [BMAXDIVN]      (a writable copy of the `humann` package; default 16)

The option sets the block size of the suffix-array sort, not its result. HUMAnN has no command-line
option for the index build; --bowtie-options covers the alignment only.
"""
import pathlib
import sys

n = int(sys.argv[2]) if len(sys.argv) > 2 else 16
path = pathlib.Path(sys.argv[1]) / "config.py"
text = path.read_text()
old = "bowtie2_build_opts=[]\n"
assert text.count(old) == 1, f"expected once, found {text.count(old)} times: {old!r}"
path.write_text(text.replace(old, f'bowtie2_build_opts=["--bmaxdivn","{n}"]\n'))
print(f"patched: bowtie2-build --bmaxdivn {n}")
