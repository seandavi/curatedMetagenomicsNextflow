# 0021. Acquire reads SRA-first with ENA fallback

- **Status:** Accepted
- **Date:** 2026-12-25
- **Deciders:** Sean Davis

## Context

[ADR-0014](0014-ena-first-read-acquisition.md) chose ENA first, so that runs
whose SRA object has no QUALITY column would not fail in `fasterq-dump`. A
parsing bug (#140) meant ENA was never used: every run came from SRA.

Before repairing it we measured both sources from an Alpine compute node on
2026-12-25, with three runs of 0.4 to 2.8 GB:

| Source | Speed | Downloads that completed |
|---|---|---|
| ENA (`ftp.sra.ebi.ac.uk`, HTTPS) | 1.4 to 2.0 MB/s | 5 of 9 (one hit the test's 15 min limit, three were dropped) |
| SRA (AWS Open Data) | 42 to 53 MB/s | 3 of 3 |

Missing qualities are also no longer what we lose samples to. Of the 473 samples
dropped at `fasterq_dump` in the 90 days before this decision, none has a
`fasterq-dump` error in its log, which points to the download:

- **333 stopped at about one hour,** our own limit on the download.
- **140 stopped at another time.** 126 of these were still unresolved when
  checked on 2026-12-26: 123 have a run that SRA's AWS mirror doesn't hold, and
  ENA lists FASTQ for all but one of those.

## Decision

We acquire each run from **SRA first** and use **ENA only when SRA's download or
`fasterq-dump` fails**. Downloads from both resume after a drop and have no limit
on total time, only a stall check (`bin/curl_resume`). ENA files are kept only if
all of them match ENA's md5s (`bin/fetch_ena`).

*Added 2026-12-26 (#158):* SRA's copy can also be incomplete without failing. If it
has under 90% of the bases ENA lists for the run, we discard it and use ENA. If
ENA has no count or can't be reached, we keep SRA's reads and record the source
as `SRA-unchecked`.

The source of each accession is recorded as `read_source` in `manifest.json`
under `software_versions`.

## Alternatives considered

- **Repair ENA-first as designed** — rejected: about 25 times slower on every
  sample to help the few that need it, and hundreds of tasks at once would
  load ENA's server.

## Consequences

- Nothing changes for runs that already worked: they came from SRA before too.
- Samples that failed on a missing QUALITY column or the one-hour limit can be
  retried. The fallback was tested on a run SRA doesn't have (ERR18261048), not
  on one without qualities: we found none among recent failures.
- Ten samples that had hit the one-hour limit (runs of 6 to 20 GB) were retried
  with 2.3.5 on 2026-12-26, and all ten completed, from SRA.
- The fallback can be slow, since ENA drops connections. Downloads resume, but a
  large run may still fail and need the task's retry.
- ENA's FASTQ for runs without qualities has synthetic scores, so quality
  trimming does nothing there. `read_source` identifies these samples.

## References

- #140; supersedes the source order of [ADR-0014](0014-ena-first-read-acquisition.md)
