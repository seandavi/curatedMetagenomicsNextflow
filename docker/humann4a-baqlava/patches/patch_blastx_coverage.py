#!/usr/bin/env python3
"""Patch HUMAnN 4.0.0a2's blastx_coverage so its time is not quadratic in the hits per gene (issue 24).

Usage: patch_blastx_coverage.py PACKAGE_DIR      (a writable copy of the `humann` package)

As shipped, hit positions are appended to a string held in a dict, which copies the string for every
hit. Here each hit is one 8-byte integer (start << 32 | stop) in an array per gene, less than the
string takes. The covered length is then the union of the distinct intervals, the same whole number
as the size of the set of positions it replaces. The gene length is still the last one read (issue 19).

Every edit asserts that the text it replaces occurs exactly once.
"""
import pathlib
import sys

path = pathlib.Path(sys.argv[1]) / "search" / "blastx_coverage.py"
text = path.read_text()


def once(text, old, new):
    assert text.count(old) == 1, f"expected once, found {text.count(old)} times: {old!r}"
    return text.replace(old, new)


text = once(text, "from collections import defaultdict\n", "from array import array\nfrom collections import defaultdict\n")
text = once(text, "protein_hits = defaultdict( str )", "protein_hits = defaultdict( lambda: array('q') )")
text = once(text, 'protein_hits[protein_name]+="{0}-{1};".format(subject_start_index, subject_stop_index)',
            "if subject_start_index < 0 or subject_stop_index >= 1 << 31:\n"
            "                raise ValueError('hit position out of range on ' + protein_name)\n"
            "            protein_hits[protein_name].append(subject_start_index << 32 | subject_stop_index)")
i = text.index("        # compile the hit positions\n")
j = text.index("        try:\n", i)
text = text[:i] + """        # length of the union of the distinct hit ranges
        covered = 0
        covered_to = 0
        for hit in sorted(set(hit_positions)):
            start_index, stop_index = hit >> 32, hit & 0xFFFFFFFF
            if stop_index > covered_to:
                covered += stop_index - max(start_index, covered_to)
                covered_to = stop_index

""" + text[j:]
text = once(text, "len( range_hit_positions )", "covered")
path.write_text(text)
print("patched: blastx_coverage")
