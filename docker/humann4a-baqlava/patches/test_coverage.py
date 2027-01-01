"""Check the patched blastx_coverage against a plain count of positions, and its range check."""
import random
import types

from humann.search import blastx_coverage as b

random.seed(1)
hits = []
for g in range(300):
    length = random.randint(30, 400)
    for _ in range(random.randint(1, 8)):
        start = random.randint(0, length - 1)
        hits.append((f"g{g}", length * 3, "q", 1, "bug", 1, start, random.randint(start, length)))


def run(rows):
    b.utilities = types.SimpleNamespace(get_filtered_translated_alignments=lambda *a, **k: iter(rows))
    return b.blastx_coverage("unused", 50, log_messages=True)


want = {}
for name, length, *_, start, stop in hits:
    want.setdefault((name, length // 3), set()).update(range(start, stop))
want = {name for (name, length), covered in want.items() if len(covered) / length * 100 >= 50}
assert 0 < len(want) < 300 and run(hits) == want

for bad in ((-1, 5), (1, 2**32)):
    try:
        run([("g", 300, "q", 1, "bug", 1, *bad)])
    except ValueError:
        continue
    raise AssertionError(f"accepted {bad}")
print("blastx_coverage: ok")
