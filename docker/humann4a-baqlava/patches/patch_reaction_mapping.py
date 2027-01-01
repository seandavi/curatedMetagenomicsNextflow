#!/usr/bin/env python3
"""Patch HUMAnN 4.0.0a2 to load only the sample's genes from the gene-to-reaction mapping (issue 23).

Usage: patch_reaction_mapping.py PACKAGE_DIR      (a writable copy of the `humann` package)

1. humann.py: the reactions and pathways databases are loaded after gene families, not before Bowtie2.
2. store.py: the mapping is read line by line, and only genes with a score in the sample are kept.
   Their order within a reaction is kept, so a reaction's sum adds the same numbers in the same order.
   Every reaction name is kept, because the pathway parser looks names up.

Known difference: UNMAPPED and UNINTEGRATED in the pathway table can move in the last digits (up to
2e-14 relative), also with PYTHONHASHSEED=0. Their compression constant is a sum over a Python set of
genes (quantify/modules.py, compute_gene_abundance_in_pathways), and a smaller set is walked in
another order. With patch_sorted_gene_sum.py applied to both copies the tables are byte-identical.

Every edit asserts that the text it replaces occurs exactly once.
"""
import pathlib
import sys

pkg = pathlib.Path(sys.argv[1])


def once(text, old, new):
    assert text.count(old) == 1, f"expected once, found {text.count(old)} times: {old!r}"
    return text.replace(old, new)


main = (pkg / "humann.py").read_text()
start, end = "    # Load in the reactions database\n", "    # Start timer\n"
last_step = "    # Identify reactions and then pathways from the alignments\n"
assert main.count(start) == 1 and main.count(last_step) == 1
i = main.index(start)
j = main.index(end, i)
load = once(main[i:j], "ReactionsDatabase(config.pathways_database_part1)",
            "ReactionsDatabase(config.pathways_database_part1, keep=set(gene_scores.gene_list()))")
main = once(main[:i] + main[j:], last_step, load + last_step)

store = (pkg / "store.py").read_text()
i, j = store.index("class ReactionsDatabase"), store.index("class PathwaysDatabase")
db = store[i:j]
db = once(db, "def __init__(self, database=None):", "def __init__(self, database=None, keep=None):")
db = once(db, "readlines = [line.decode('utf-8') for line in file_handle.readlines()]",
          "readlines = (line.decode('utf-8') for line in file_handle)")
db = once(db, "                    # store the data\n",
          "                    if keep is not None:\n"
          "                        data=[gene for gene in data if gene in keep]\n\n"
          "                    # store the data\n")

(pkg / "humann.py").write_text(main)
(pkg / "store.py").write_text(store[:i] + db + store[j:])
print("patched: reaction mapping")
