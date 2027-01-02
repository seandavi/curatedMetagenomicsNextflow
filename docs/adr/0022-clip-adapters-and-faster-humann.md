# 0022. Clip adapters, and run HUMAnN 4 with faster DIAMOND options and a patched image

- **Status:** Proposed
- **Date:** 2027-01-01
- **Deciders:** Sean Davis, Levi Waldron

## Context

The published HUMAnN 4 samples have to be run again for the fixes of #141 and #142.
Anything else that changes results should go in before that rerun, so that it
happens once.

- **Adapters.** KneadData's Trimmomatic step trimmed on quality only. In a random 500
  of the published HUMAnN samples, 31% have adapter in over 1% of their reads.
  HUMAnN can place such reads by their adapter rather than by their gene.
- **Cost.** DIAMOND is the largest part of HUMAnN's time. Two steps of HUMAnN's
  Python, and its `bowtie2-build` call, take more time or memory than they need.

## Decision

1. Clip TruSeq and Nextera adapters in KneadData's Trimmomatic step, for every step
   that follows: `ILLUMINACLIP:adapters.fa:2:30:7` before the quality trimming.
2. Run the `humann4.0.0a2` bundle's DIAMOND with
   `--top 1 --sensitive --shapes 8 --outfmt 6 -c 1`.
3. Patch HUMAnN in that bundle's image (`docker/humann4a-baqlava/patches`).

These go out as a new 2.Y version.

**What clipping does** in ten samples run with and without it: in the seven with
adapter, gene families moved by 0.03 to 0.19 (Bray-Curtis) and MetaPhlAn profiles by
0.002 to 0.05, with 0 to 36 more SGBs and none lost. In the three without, everything
moved by less than 0.0003.

## Alternatives considered

- **Clip for HUMAnN only** — keeps MetaPhlAn profiles comparable with those already
  published, but the two would then be made from different reads.
- **DIAMOND's default or `--mid-sensitive`** — faster, but they lose more of the
  low-identity hits, above all with short reads.
- **Patch HUMAnN at run time** — no new image, but every task would have to do it.

## Consequences

- MetaPhlAn profiles made before this version are from unclipped reads. Comparing
  them with new ones is only safe for samples without adapter.
- `-c 1` needs more memory. Most samples fit in 48 GB; the rest are retried with
  48 GB more each time, up to the site's cap: 220 GB on Alpine and Anvil, 120 GB on
  Bridges-2. The deepest cMD sample needed 102 GiB with HUMAnN unpatched.
- Poly-G tails, from two-color sequencers, are still not trimmed.

## References

- #141, #142
