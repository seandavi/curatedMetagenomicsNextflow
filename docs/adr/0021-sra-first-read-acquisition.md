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

Half of 200 recent `fasterq_dump` failures were not about quality at all: they
stopped at our own one-hour limit on the `.sra` download, on files of 5 to 8 GB.

## Decision

We acquire each run from **SRA first** and use **ENA only when SRA's download or
`fasterq-dump` fails**. Downloads from both resume after a drop and have no limit
on total time, only a stall check (`bin/curl_resume`). ENA files are kept only if
all of them match ENA's md5s (`bin/fetch_ena`).

The source of each accession is recorded as `read_source` in `manifest.json`
under `software_versions`.

## Alternatives considered

- **Repair ENA-first as designed** — rejected: about 25 times slower on every
  sample to help the few that need it, and hundreds of tasks at once would
  load ENA's server.

## Consequences

- Nothing changes for runs that already worked: they came from SRA before too.
- Samples that failed on a missing QUALITY column or the one-hour limit can be
  retried.
- ENA's FASTQ for runs without qualities has synthetic scores, so quality
  trimming does nothing there. `read_source` identifies these samples.

## References

- #140; supersedes the source order of [ADR-0014](0014-ena-first-read-acquisition.md)
