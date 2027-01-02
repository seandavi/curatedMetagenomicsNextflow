# Changelog

All notable changes to this pipeline are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
The version is the git tag, the `manifest.version` in `nextflow.config`, and the
workflow revision the orchestrator dispatches — keep all three in lockstep.

Results are comparable within a 2.Y line. A change that substantively alters
output values bumps Y; everything else (fixes that leave results alone, site
profiles, resources, which files are published) bumps Z.

## [Unreleased]

Next version: 2.6.0. Don't mix its results with 2.5.x or earlier.

### Changed

- **Adapters are clipped (ADR-0022).** KneadData's Trimmomatic step removes TruSeq
  and Nextera sequence. Every output can change for samples that have adapter; in
  tests, samples without it hardly changed.
- **HUMAnN 4.0.0a2 runs DIAMOND with `--sensitive --shapes 8 -c 1` (ADR-0022),**
  which is faster. Gene families, reactions and pathways change slightly. Deep
  samples can need more than the 48 GB of the first attempt and are retried with more.
- **The `humann4.0.0a2` image is patched** (`docker/humann4a-baqlava/patches`): less
  time and memory for reactions and pathways, the coverage filter and
  `bowtie2-build`. Only the last digits of `UNMAPPED` and `UNINTEGRATED` change in
  HUMAnN's own tables; values in the `_cpm` and `_relab` tables can round differently.
  New tag `4.0.0a2-1.2.0-p1`; the old one stays for released versions.

### Fixed

- **HUMAnN is retried with more memory when DIAMOND or Bowtie2 is killed for it.**
  HUMAnN exits 1 then, which got three attempts and was not counted as out of
  memory; the task now exits 137 and gets five.

## [2.5.2] - 2026-12-26

### Fixed

- **An incomplete SRA copy of a run is no longer accepted (#158).** Some hold one
  mate of each pair, or half the pairs, and `fasterq-dump` succeeds anyway: 502
  samples were profiled on about half their reads. Reads from SRA are now
  compared with ENA's base count, and a run with under 90% of it is downloaded
  from ENA instead. If ENA has no count, SRA's reads are used and `read_source`
  says `SRA-unchecked`. Results change only for samples with such a run.

## [2.5.1] - 2026-12-25

### Changed

- **`rarefied.fastq` is no longer published (#147).** It took about 0.28 GB per
  sample. No other reads are published, so getting it back means downloading
  the runs again, repeating host removal, and subsampling with the recorded
  `rarefy_reads` and `rarefy_seed`. The rarefied branch still uses the file
  inside the run, so every other output is unchanged.

## [2.5.0] - 2026-12-25

Don't mix HUMAnN or BAQLaVa results from this version with earlier ones. For
single-end samples only the HUMAnN 4 reaction and pathway tables change.
MetaPhlAn results are unchanged.

### Changed

- **The `anvil` profile uses ACCESS project `bio260343`** for `store_dir` and
  the singularity bind; `cis240955` expires 2026-12-31
  (nextflow_telemetry#552). Released versions keep the old path. Runs
  dispatched by nf-client are unaffected, because its submit template sets
  both; a direct `-profile anvil` run of a release must override both.

### Fixed

- **HUMAnN 4 reactions and pathways use the full gene-to-reaction mapping
  (#141).** The `humann4.0.0a1` and `humann4.0.0a2` bundles read HUMAnN's demo
  file, which has genes for 1,868 of 8,725 reactions, because
  `--utility-database` doesn't change the path HUMAnN built at import. `humann`
  now runs from a task-local copy of the package whose `humann.cfg` names the
  staged database, and fails before the search if the path is any other.
  **Every reaction and pathway table from these bundles changes**; gene
  families and `humann3.9` don't. The full mapping needs more time and memory.
- **HUMAnN counts both mates of a pair (#142).** They reached HUMAnN with the
  same read name, and HUMAnN identifies reads by name, so two mates shared the
  weight of one read and a translated hit for one hid the other. `humann` now
  numbers the reads first, so a pair counts as two reads. **Every HUMAnN table
  changes, gene families included, for every bundle.** The read names BAQLaVa
  gets change too. MetaPhlAn is not affected.
- **Reads come from SRA first, ENA second (#140, ADR-0021).** ENA was meant to
  be first but was never used, because of a parsing bug. Measured from Alpine it
  is about 25 times slower than SRA and drops connections, so it is now the
  fallback for runs SRA can't deliver, such as those without a QUALITY column.
  Runs that already worked are unaffected. `manifest.json` records each
  accession's source as `read_source`, under `software_versions`.
- **Large runs no longer fail at one hour.** Downloads resume after a drop and
  stop only when stalled, instead of after a fixed 3,600 s.

## [2.4.4] - 2026-10-18

### Fixed

- **BAQLaVa no longer fails on sample ids containing `gz` or `fq`.** BAQLaVa
  chooses a reader by substring on the whole input path (biobakery/baqlava#4),
  so a sample whose random id contained `gz` was opened as gzip and one with
  `fq` was parsed as FASTQ, failing every retry. The input is now linked as
  `baqlava_input_bowtie2_unaligned.fa` and the profile renamed back to
  `<sample>_BAQLaVa_profile.txt`, header included. Output paths and contents
  are unchanged.

## [2.4.3] - 2026-10-17

### Changed

- **Read intermediates are deleted as soon as nothing needs them (#126).**
  Work directories had held about 60–90 GB per sample of dead files until the
  run ended (618 GB for one 10-sample Bridges-2 run). Now:
  - `fasterq_dump` deletes the `.sra` after conversion, and the uncompressed
    FASTQs once `out.fastq.gz` is written; `local_fastqc` does the same for
    its copied FASTQs.
  - `kneaddata` keeps only `out.fastq`, the line counts and the log.
  - `humann` keeps only `out_bowtie2_unaligned.fa` (BAQLaVa's input) and its
    log from `out_humann_temp/`.

  Every deletion happens after all outputs and published files are written,
  including the line-count files that count the intermediates, so results are
  unchanged. The SRA conversion is not streamed.

## [2.4.2] - 2026-10-17

### Fixed

- **BAQLaVa translated search failed (exit 1).** HUMAnN 4.0.0a2 exits on any
  protein database file whose name lacks its UniRef version (`2019_06`), and
  BAQLaVa's DIAMOND database has no such tag. The `baqlava` task now links
  those files into `protdb/` with `_2019_06` appended. BAQLaVa passes HUMAnN
  only the folder, and DIAMOND reads the linked file unchanged.

## [2.4.1] - 2026-10-17

### Fixed

- **BAQLaVa failed on every real sample (exit 1).** Its internal HUMAnN calls
  used HUMAnN's default utility database, `utility_DEMO` in the image, and
  HUMAnN refuses a non-demo input against it. The `baqlava` task now takes the
  bundle's utility mapping database and appends `--utility-database` to both
  BAQLaVa passthrough parameter sets, after BAQLaVa's own defaults.

## [2.4.0] - 2026-10-17

### Added

- **Optional BAQLaVa viral profiling (`skip_baqlava`, default `true`; #119,
  ADR-0020).** With `--skip_baqlava false` (which requires
  `--skip_humann false --humann_bundle humann4.0.0a2`, or the run fails at
  start-up), BAQLaVa 1.2.0 profiles the reads the bundle's HUMAnN left
  unaligned (`--humann-depleted-fasta`). That avoids a second MetaPhlAn or
  ChocoPhlAn pass, and also avoids BAQLaVa's own depletion step, which would
  run against HUMAnN's bundled demo database. Publishes
  `<sample>/baqlava/<sample>_BAQLaVa_profile.txt`. Adds `baqlava` and
  `baqlava_image` to the manifest's `software_versions`. `MARK_COMPLETE` waits
  for the step.
- **`baqlava_db` database process (#118):** the BAQLaVa nucleotide (bowtie2)
  and protein (DIAMOND) databases, ~1.9 GB, cached as `baqlava_db/<bundle>/`.
  Staged by `--databases_only` when `skip_baqlava` is false.
- **`humann4.0.0a2` HUMAnN bundle.** Same `mpa4.1.1_vOct22` profile and HUMAnN
  databases as `humann4.0.0a1` (HUMAnN 4.0.0a2 only changes its version
  checks), in `ghcr.io/seandavi/humann-baqlava:4.0.0a2-1.2.0`. The pairing
  BAQLaVa 1.2.0 is tested with; the only bundle that offers BAQLaVa.
- **`baqlava_container` bundle field.** `humann4.0.0a2` sets it to
  `ghcr.io/seandavi/humann-baqlava:4.0.0a2-1.2.0` (`docker/humann4a-baqlava`,
  #117); `humann3.9` has none.

### Changed

- `humann` also emits its `out_humann_temp/out_bowtie2_unaligned.fa` (not
  published). When HUMAnN selects no species and so writes no such file, the
  input reads stand in for it.

## [2.3.2] - 2026-10-14

### Added

- **`-profile bridges2` for PSC Bridges-2 (RM-shared).** RM-shared rejects jobs
  above 2000 MB per core and caps a job at 64 cores and 3 days. The
  nextflow_telemetry submit template raises each task's cores to fit its memory,
  so `resourceLimits` caps memory at 120 GiB (62 cores) and time at 24 h.

No output changes: per nextflow_telemetry ADR-0004 this is a revision bump on the
registered workflow, not a new workflow id.

## [2.3.1] - 2026-10-13

### Fixed

- **A sample's completion no longer waits on every other sample in its run.**
  `sample_manifest` collated version files with `collectFile`, which emits only
  when its whole input channel closes, so every sample's manifest (and
  `MARK_COMPLETE`, which gates on it) waited for the slowest sample's MetaPhlAn,
  retries included. Observed in the 2.3.0 pilot: 11 finished samples held for
  11+ hours behind one 165 GiB attempt-3 retry. Versions are now grouped per
  sample with `groupTuple(size: n)`. Verified with a two-sample stub run where
  one sample's MetaPhlAn is delayed 90 s: before, both `MARK_COMPLETE`s finish
  together; after, the fast sample finishes ~90 s earlier.
- **Retries are capped at 220 GiB / 24 h on Alpine and Anvil** (`process.resourceLimits`).
  Memory is `baseline x task.attempt` and the policy allows attempt 5 (275 GiB), which
  no default-partition node can hold (Alpine `acpu` 240 GiB nodes; Anvil `shared`
  237 GiB per job). Attempts 1-4 (55/110/165/220 GiB for MetaPhlAn) are unchanged.
- **Alpine `process.queueSize` 200 -> 100.** The `cpu-normal` QOS allows 1000 submitted
  jobs per user across all runs; at 10 concurrent runs, 100 each stays under it.

No output changes: per nextflow_telemetry ADR-0004 this is a revision bump on the registered
`cmgd_mpa4.2 2.3.0`, not a new version.

## [2.3.0] - unreleased

First full-corpus output epoch: MetaPhlAn 4.2.6 with the vJan26 index by
default, HUMAnN only through version-pinned bundles (still off by default).
Includes everything from 2.2.1-2.2.3.

### Changed
- **Resource requests sized from real traces** (nextflow_telemetry
  `docs/research/resource-tuning-2.3.0.md`; 1,678 tasks from 121 samples on
  2.2.x). First-attempt cpus / memory / time: `fasterq_dump` 4 / 6 GiB / 6 h,
  `kneaddata` 8 / 8 GiB / 3 h, `metaphlan_unknown_viruses_lists` 16 / **55 GiB**
  (was 47) / 6 h full and 2 h rarefied, `metaphlan_markers` 2 / 16 GiB / 2 h,
  `sample_to_markers` 2 / 20 GiB / 2 h, `kraken2` 8 / 20 GiB / 2 h,
  `resistome_kma` 2 / 3.5 GiB / 1 h, and `fastqc`, `rarefy_fastq`, `bracken`,
  `sample_manifest`, `MARK_COMPLETE` 1 / 1792 MiB / 1 h. Memory and now time
  scale with `task.attempt`. On Anvil the full-branch MetaPhlAn gets 30 cpus,
  which 55 GiB already bills for there (`MaxMemPerCPU=1896M`). The doc estimates
  29% fewer allocated CPU-hours and 20% fewer Anvil SUs per sample than 2.3.0
  with only the MetaPhlAn memory raised. The MetaPhlAn sizes are vJan26
  estimates; re-measure them in the rehearsal batch.
- **Default MetaPhlAn profile is `mpa4.2.6_vJan26`** (#105): MetaPhlAn 4.2.6
  with the `mpa_vJan26_CHOCOPhlAnSGB_202605` index (about 72k SGBs, 13,669 more
  than vJan25), `--db_dir`/`--mapout`. **This changes the published taxonomy**
  (new SGBs and a new database version in every profile header), so 2.3.0 is
  a new output epoch; `--metaphlan_profile mpa4.2.2_vJan25` reproduces the 2.2.x
  main pass. 4.2.6, not 4.2.5: 4.2.5 rejects `--input_type mapout` without
  `--mapout`/`--no_map`, which is how `metaphlan_unknown_list` and
  `metaphlan_markers` read the map file back. MetaPhlAn 4.2.6's `--version`
  still prints `4.2.5` (upstream did not bump it), so `manifest.json`
  `software_versions.metaphlan` records `4.2.5` for this profile.
- **Base image moved to GHCR, rebuilt with MetaPhlAn 4.2.6 and without HUMAnN**
  (ADR-0019). `process.container` (and the default profile's container) is now
  `ghcr.io/seandavi/curatedmetagenomics:metaphlan4.2.6`, built from
  `docker/Dockerfile` and published by `.github/workflows/base-image.yml`
  (replacing the manual Cloud Build). MetaPhlAn 4.2.6 is installed from its
  GitHub release tarball, hash-pinned, because it is not on PyPI. The rest of
  the toolchain is unchanged: KneadData 0.12.3, Trimmomatic 0.39, bowtie2
  2.5.4, samtools 1.21, minimap2 2.30, FastQC 0.12.1, seqtk, sratoolkit 3.2.1
  (now pinned by URL; NCBI's `current` moved past the hardcoded path), awscli,
  pigz, pv, Java 17 on Debian 12 (`python:3.9-bookworm`).
- **Named MetaPhlAn profiles replace `metaphlan_index`** (ADR-0018, #99).
  `conf/metaphlan_profiles.config` registers pinned units of container,
  MetaPhlAn version, index and version-specific CLI options (`--bowtie2db` /
  `--bowtie2out` through 4.1.x, `--db_dir` / `--mapout` from 4.2):
  `mpa4.2.6_vJan26` (default, see above), `mpa4.2.2_vJan25` (the 2.2.x main
  pass), `mpa4.1.1_vJun23` and `mpa4.1.1_vOct22`. **Breaking:**
  `--metaphlan_index` is removed (no alias); use `--metaphlan_profile`.
  An unknown profile fails at start-up listing the valid names. The manifest's
  `parameters.metaphlan_index` is now `parameters.metaphlan_profile`, and
  `humann_metaphlan_index` is now `humann_metaphlan_profile`.
- HUMAnN bundles name a profile (`metaphlan_profile`) instead of carrying
  `metaphlan_container` / `metaphlan_version` / `metaphlan_index` /
  `metaphlan_db_option`. When a bundle's profile equals `metaphlan_profile`,
  HUMAnN reuses the main full-branch profile: no `metaphlan_for_humann` task and
  no second index install, and a copy is published under
  `humann/<bundle>/metaphlan/` as before. Neither current bundle reuses the main
  pass. The main pass's published outputs are unchanged.
- One `install_metaphlan_db` process installs any profile's index (the HUMAnN
  side calls it as `metaphlan_db_humann`, only when it needs a different
  profile). Cache paths stay `store_dir/metaphlan/<index>/`, so existing stores
  are reused.
- **Read acquisition is now ENA-first with an SRA fallback** (`fasterq_dump`).
  A class of SRA runs is archived without a QUALITY column, which makes
  `fasterq-dump` exit 3 (`the input data is missing the QUALITY-column`);
  under the retry/`ignore` policy those samples were dropped and dead-lettered.
  All 14 DLQ jobs in the 2.0.7 batch failed this way, yet the reads are
  published and downloadable as FASTQ from EBI/ENA. The process now resolves
  `fastq_ftp` via the ENA `filereport` API, downloads over HTTPS and verifies
  `fastq_md5`, and falls back per run to the original `curl .sra + fasterq-dump`
  path when ENA serves no FASTQ (ingestion lag, submitted-only, controlled
  access). No container change; the downstream output contract is unchanged.
  Note: ENA FASTQ for quality-less runs carries synthetic qualities, so the
  quality-trim step is a no-op for those samples (curation caveat). See ADR-0014.
  Output-neutral in practice: only affects which source serves the bytes, not
  the profiling contract.
- **HUMAnN database caches are keyed by bundle** (`chocophlan/<bundle>/`,
  `uniref/<bundle>/`, `utility_mapping/<bundle>/`) and the DB processes run in
  the bundle's containers rather than the base image; previously cached
  `chocophlan/full/` etc. are not reused (re-download once). ADR-0016
  supersedes ADR-0002.
- ChocoPhlAn, UniRef and utility-mapping databases are fetched only when
  `skip_humann=false`; previously they ran on every run regardless.
- **Reference-database cache (`storeDir`) paths are now keyed by version**
  (#83). Previously every database lived at a fixed name (`metaphlan`,
  `kraken_db`, `card_db`, `card_kma_db`, …), so changing `metaphlan_index`,
  `kraken_db_url` or `card_db_url` silently reused whatever was cached. Layout
  is now `<store_dir>/<db_name>/<version_key>/` (MetaPhlAn: the index; Kraken2
  and CARD: URL basename without archive extension; `card_kma_db` shares the
  CARD key; ChocoPhlAn/UniRef: their params; utility mapping: `full`). The
  KneadData `human_genome`/`mouse_C57BL` paths are unchanged (no version
  parameter selects them). See the `databases.nf` header and the README
  "Reference Database Cache Layout".
- `metaphlan_unknown_viruses_lists`, `metaphlan_unknown_list` and
  `metaphlan_markers` now pass the staged `${metaphlan_db}` to `--db_dir`
  instead of the hardcoded literal `metaphlan`.

### Added
- **`humann4.0.0a1` bundle** (#87): HUMAnN 4.0.0a1 with MetaPhlAn 4.1.1 and the
  `mpa_vOct22_CHOCOPhlAnSGB_202403` index, plus the bundle's v4-alpha
  ChocoPhlAn/UniRef/utility-mapping databases. HUMAnN 4.0.0a1 has no usable
  upstream image, so `docker/humann4a/` is built and published to
  `ghcr.io/seandavi/humann:4.0.0a1` by `.github/workflows/humann4a-image.yml`
  (ADR-0017). `humann3.9` stays the default; `skip_humann` stays `true`.
- **HUMAnN subworkflow driven by version-pinned bundles** (ADR-0016, #85).
  `--humann_bundle` (default `humann3.9`, registry in
  `conf/humann_bundles.config`) selects the HUMAnN and MetaPhlAn containers,
  the MetaPhlAn version/index and the ChocoPhlAn/UniRef/utility-mapping DB
  names as one unit; an unknown bundle fails at start-up listing the valid
  names (only when `--skip_humann false`). The new `HUMANN` subworkflow runs
  `metaphlan_for_humann` (MetaPhlAn 4.1.1, `mpa_vJun23_CHOCOPhlAnSGB_202307`)
  then `humann` on the full-depth branch only, with its own databases staged
  by `DATABASES` (so `--databases_only --skip_humann false` fetches them).
  Output is published to `<sample>/humann/<bundle>/` with the profile in
  `metaphlan/`; the main-pass taxonomy is unchanged.
  `skip_humann` stays `true` by default. The manifest records the HUMAnN-pass
  versions under `metaphlan_humann`, `bowtie2_humann` and `humann`, plus
  `parameters.humann_bundle` and `humann_metaphlan_index`.
- `humann_maxforks` (default 4) throttles concurrent `humann` tasks.
- **`--databases_only`** pre-stages the reference databases into `store_dir`
  without sample inputs or per-sample processes, so downloads no longer have
  to happen inside a production batch. Database processes are now invoked
  only from a `DATABASES` subworkflow (`modules/subworkflows/databases.nf`).
  See #84.

### Fixed
- **An OOM kill of bowtie2 inside MetaPhlAn exited 1, so the OOM retry never
  fired** (#107). The cgroup OOM killer takes `bowtie2-align`, bowtie2's wrapper
  reports `bowtie2-align exited with value 137` (or `died with signal 9`), and
  MetaPhlAn exits 1. The task then got the generic single retry, and a sample
  that OOMed twice was dropped. `bin/bowtie2_oom_to_137` wraps the MetaPhlAn
  steps that run bowtie2 (`metaphlan_unknown_viruses_lists`,
  `metaphlan_for_humann`) and exits 137 in that case, so the 137..140 policy
  (up to 4 attempts, memory × attempt) applies. Reproduced with MetaPhlAn 4.2.6
  under a memory-capped container: exit 1 before, 137 after.
- **`manifest.json` `software_versions` was incomplete.** It only listed the
  three tools whose `versions.yml` `sample_manifest` staged (fasterq-dump/awscli/
  fastqc from read acquisition, kneaddata/trimmomatic/bowtie2, metaphlan) and
  silently omitted every step added since: `kraken2`, `bracken`, the resistome
  `kma`, the post-decontamination `fastqc`, and `humann` when enabled. Each
  step's `versions.yml` is now collated per sample (via `collectFile`) into the
  single file `build_manifest.py` globs, so `software_versions` reflects every
  tool that actually ran. Skipped optional steps contribute nothing (their
  version channels start empty), and the HUMAnN invocation moved ahead of the
  manifest so its versions are captured when that branch is on.
- The HUMAnN-side MetaPhlAn steps (`metaphlan_db_humann`,
  `metaphlan_for_humann`) passed `--db_dir`, which MetaPhlAn 4.1.x rejects
  (`unrecognized arguments: --db_dir`; 4.1 calls it `--bowtie2db`). The option
  is now the bundle field `metaphlan_db_option`. Found by the Alpine pilot
  (#88).
- `humann` passed `--utility-database`, which HUMAnN 3.9 doesn't have
  (`unrecognized arguments`; only 4.0 alpha added it). It is now the bundle
  field `humann_utility_db_option`, null for `humann3.9`. Found by the Alpine
  pilot (#88).
- The recorded HUMAnN version was `SyntaxWarning:`: the 3.9 container prints
  Python 3.12 `SyntaxWarning`s before `humann v3.9`, and the version capture
  took the second word of the merged output. It now reads the `humann` line.

### Removed
- **HUMAnN is no longer in the base image** (#89). It was HUMAnN 4.0.0a1,
  unused since HUMAnN moved to bundles, each of which brings its own container
  (ADR-0016).
- `docker/cloudbuild.yaml` and `docker/docker_build.sh` (the manual base-image
  build; superseded by `.github/workflows/base-image.yml`).
- The `chocophlan` and `uniref` parameters (now bundle fields) and the
  `withName` entries for `humann` and the HUMAnN DB processes in
  `conf/base.config` (resources are set in the process bodies).

### Migration (one-time, before the first run of this version)
**MetaPhlAn vJan26 index.** The new default installs into a new cache
directory, `<store_dir>/metaphlan/mpa_vJan26_CHOCOPhlAnSGB_202605/` (about
48 GB to download: 41.7 GB bowtie2 index plus 6.0 GB of marker files; more once
unpacked). The vJan25 directory is left alone and still serves
`--metaphlan_profile mpa4.2.2_vJan25`. Pre-stage it with `--databases_only`
before the first batch so the download does not happen inside one:

```sh
nextflow run seandavi/curatedMetagenomicsNextflow -revision 2.3.0 \
  -profile alpine,r2 --databases_only --store_dir "$STORE"
```

The vJan26 SGB-to-GTDB r226 mapping ships with MetaPhlAn 4.2.5+
(`metaphlan/utils/mpa_vJan26_CHOCOPhlAnSGB_202605_SGB2GTDB_r226.tsv`); GTDB
conversion stays a post-processing step (ADR-0013).

**Keyed store layout** (stores last used by 2.2.x).
Existing stores must be moved into the keyed layout or the databases will be
re-downloaded. Defaults assumed (substitute the key if a different
index/URL was used; skip directories that do not exist). `.command.*` and
`versions.yml` are copied because `storeDir` requires every declared output in
the keyed directory. Verified against a simulated old-layout store with a stub
run (the four databases below were reported as stored/skipped). See the README
"Reference Database Cache Layout" for HUMAnN directories.

```sh
STORE=/projects/seda0001_amc/cmgd/store          # Alpine
STORE=/anvil/projects/x-cis240955/cmgd/store     # Anvil (keep only one STORE= line)

cd "$STORE"
mkdir -p metaphlan.new/mpa_vJan25_CHOCOPhlAnSGB_202503
mv metaphlan metaphlan.new/mpa_vJan25_CHOCOPhlAnSGB_202503/metaphlan
cp -p .command.* versions.yml metaphlan.new/mpa_vJan25_CHOCOPhlAnSGB_202503/
mv metaphlan.new metaphlan

mkdir -p kraken_db.new/k2_pluspf_16_GB_20260226
mv kraken_db kraken_db.new/k2_pluspf_16_GB_20260226/kraken_db
cp -p .command.* kraken_db.new/k2_pluspf_16_GB_20260226/
mv kraken_db.new kraken_db

mkdir -p card_db.new/broadstreet-v4.0.1
mv card_db card_db.new/broadstreet-v4.0.1/card_db
cp -p .command.* card_db.new/broadstreet-v4.0.1/
mv card_db.new card_db

mkdir -p card_kma_db.new/broadstreet-v4.0.1
mv card_kma_db card_kma_db.new/broadstreet-v4.0.1/card_kma_db
cp -p .command.* versions.yml card_kma_db.new/broadstreet-v4.0.1/
mv card_kma_db.new card_kma_db
```

## [2.2.3] - 2026-10-08

### Added
- **`r2` storage profile** publishes outputs to Cloudflare R2
  (`s3://cmgd-raw/cmgd_nextflow/<version>/<sample_id>/…`) and becomes the
  production storage profile (`-profile alpine,r2`), replacing `gcs` per
  nextflow_telemetry ADR 0008. Keys come from `R2_ACCOUNT_ID`,
  `R2_ACCESS_KEY_ID`, `R2_SECRET_ACCESS_KEY`. Needs Nextflow >= 25.04
  (Nextflow 24.04's nf-amazon ignores the R2 endpoint); Alpine now runs
  25.10.8. Output contract unchanged: a test sample reproduced its GCS output
  file-for-file. See ADR-0015 and #79.

### Fixed
- **`-profile <site>,r2` failed on the 2.2.x line: the `r2` profile only existed
  on `main`.** The orchestrator dispatches every cluster with `r2` (ADR-0015;
  seandavi/nextflow_telemetry ADR 0008), so runs claimed under 2.2.2 would stop
  at config load. Backports `conf/profiles/r2.config` from `main` (#80)
  unchanged. Outputs publish to `s3://cmgd-raw`; needs Nextflow >= 25.04.

## [2.2.2] - 2026-10-07

### Fixed
- **Telemetry still pointed at the v1 server.** The orchestrator moved to the v2
  Cloudflare Worker, but the default `params.api_url` and `weblog.url` still
  targeted v1 (`nf-telemetry.cancerdatasci.org`). Both now default to
  `https://nf-telemetry.seandavi.workers.dev` (`/api` and `/telemetry`). The
  `rollback` profile now points at v1 (retiring) instead of the decommissioned
  Cloud Run URL. Task-log uploads require a nextflow_telemetry Worker at or
  after the lane/worker-harden deploy (which exempts `POST /task-logs` from
  bearer auth); against an older Worker they 401 and are dropped, without
  failing the task (seandavi/nextflow_telemetry#194).
- **Ad-hoc runs uploaded task logs under run name `"null"`, some with NUL
  bytes the server rejected.** A null `params.run_name` interpolates to the
  string `"null"` in the `afterScript`, so the upload guard never fired. The
  upload is now skipped when `run_name` is empty or `"null"`, NUL bytes are
  stripped from `.command.{sh,out,err}` before upload, and missing log files are
  skipped. Uploads stay best-effort (`|| true`) (seandavi/nextflow_telemetry#194).

## [2.2.1] - 2026-07-04

### Fixed
- **Resistome KMA failed on 100% of runs (`Error: 2 (No such file or
  directory)`).** KMA writes scratch files under `$TMPDIR`, and the SLURM submit
  templates export `TMPDIR` to a per-job directory that is a sibling of — and not
  bind-mounted alongside — the Nextflow `work` dir. Nextflow propagated that
  `TMPDIR` into the container via `SINGULARITYENV_TMPDIR`, so KMA loaded the CARD
  DB and read the input, then died the moment it touched `$TMPDIR`. Kraken2 and
  MetaPhlAn share the same store/binds but don't use `$TMPDIR`, so only KMA
  tripped. `resistome_kma` now sets `TMPDIR="$PWD"` (the always-mounted task work
  dir).

## [2.2.0] - 2026-07-04

### Removed
- **In-pipeline GTDB conversion.** The SGB→GTDB translation is a static
  relational mapping over the already-published MetaPhlAn profiles and needs no
  per-run compute context, so it is now done as post-processing rather than in
  the pipeline. Removed the `gtdb.nf` module (`metaphlan_to_gtdb`), the
  `sgb_to_gtdb_db` database process, the vendored `bin/cmgd_sgb_to_gtdb.py`, the
  `skip_gtdb` / `sgb2gtdb_url` parameters, and the `skip_gtdb` field in
  `manifest.json`. The per-branch `gtdb/` output subdirectory is no longer
  produced. See [ADR-0013](docs/adr/0013-remove-gtdb-conversion.md) (supersedes
  ADR-0004).

## [2.1.0] - 2026-07-04

### Added
- **Resistome profiling with KMA against CARD**, replacing the RGI/CARD step.
  KMA maps the host-decontaminated reads against a KMA-indexed CARD reference
  (the broadstreet homolog-model FASTA, indexed once into `store_dir` by the new
  `card_kma_db` process) and is cheap enough to run on **both the full and
  rarefied branches** (RGI ran full-only). Outputs are now `card_kma.*.gz`
  (`res`, `mapstat`, `aln`, `fsa`, `frag`) under `resistome/`, replacing the
  `rgi_bwt.*_mapping_data.txt.gz` tables. `rgi_aligner` is removed and
  `card_db_url` now points at the broadstreet tarball. Validated end-to-end
  against real CARD data. See [ADR-0012](docs/adr/0012-resistome-kma-card.md)
  (supersedes ADR-0007).
- **Minimal CI** (`.github/workflows/ci.yml`): a config check across all
  profiles under the current parser plus a container-free `-stub-run`, on every
  push and pull request.

### Changed
- **`nextflow.config` now parses under the strict (v2) Nextflow config parser.**
  The run-lifecycle telemetry hooks were reworked off top-level `import`/`def`
  helpers (which the v2 parser rejects) into inlined `workflow.onComplete` /
  `onError` closures. The pipeline scripts still target the v1 script grammar, so
  runs pin `NXF_SYNTAX_PARSER=v1` (set in the `justfile` recipes and the CI stub
  step) until that separate migration is done.

### Fixed
- **Telemetry `onComplete`/`onError` POSTs now actually fire.** They had silently
  never worked: `ProcessBuilder` copies its arg list into a `String[]`, which
  threw an arraycopy type-mismatch on the interpolated (GString) payload/URL and
  was swallowed by the surrounding try/catch. Fixed by coercing the arg list with
  `*.toString()`. (Pre-existing bug, unrelated to the parser rework.)
## [2.0.7] - 2026-07-02

### Changed
- **Failure isolation: a single bad sample no longer poisons its batch.** The
  default `errorStrategy` for per-sample compute processes now ends in `ignore`
  instead of `finish`. `finish` halted submission of NEW tasks on any non-OOM
  failure, so when one sample's early `fasterq_dump` failed (e.g. exit 3 on a
  bad/unavailable SRA accession) the whole batch's downstream tasks never
  launched — none of the batch-mates reached `MARK_COMPLETE` and all up-to-25
  samples were dead-lettered. Live incident: 4 bad downloads took down 56
  samples, 52 of them healthy collateral. New policy:
  `{ (task.exitStatus in 137..140 && task.attempt <= 4) ? 'retry' : (task.attempt <= 2 ? 'retry' : 'ignore') }`
  — retry the OOM/scheduler-kill family up to 4× (with escalating memory), retry
  any other failure once, then `ignore` (drop just that sample).
- Applied the same retry-then-`ignore` shape to the `google` (Google Batch)
  profile, which previously used `terminate` — strictly worse than `finish`. The
  exit-14 spot/preemption retry is preserved.

### Fixed
- **Shared/critical processes stay fail-hard.** Added `withLabel` fail-hard
  overrides so failure isolation never silently ruins a run:
  - `db_setup` — every reference/database process in
    `modules/processes/databases.nf` (install_metaphlan_db, chocophlan_db,
    utility_mapping_db, uniref_db, sgb_to_gtdb_db, kraken_db, card_db,
    kneaddata_human_database, kneaddata_mouse_database). A broken shared DB must
    stop the run loudly, not silently ruin every sample.
  - `finalize` — MARK_COMPLETE (completion sentinel) and sample_manifest
    (publish/manifest). `ignore`ing these would mark a sample complete without
    outputs or drop its manifest.
  These retry transient failures, then `finish` (never `ignore`).

### Notes
- Profile resolution: the production daemon runs `-profile alpine,gcs`. Neither
  `alpine` nor `gcs` overrides `errorStrategy`, so the effective strategy for
  that run is the `conf/base.config` default — which is exactly what this change
  fixes. The `google` profile's `terminate` override only activates under
  `-profile google` and was fixed for completeness.

## [2.0.6] - 2026-06-04

### Fixed
- `metaphlan_to_gtdb` failed with `unrecognized arguments: -m`. The container
  image (`metaphlan4.2.2`) bakes an **older** `/usr/local/bin/sgb_to_gtdb_profile.py`
  (only `-i`/`-o`) that shadowed the pipeline's vendored `bin/` copy on PATH.
  Renamed the vendored script to `cmgd_sgb_to_gtdb.py` (no name collision) and
  updated the call. (Container should also stop baking the script; the rename is
  the immediate fix.)

## [2.0.5] - 2026-06-04

### Fixed
- `metaphlan_to_gtdb` no longer wrongly reports "no SGB2GTDB mapping table
  found". It now references the downloaded table directly by its known name
  (the basename of `sgb2gtdb_url`) instead of `find`-ing the staged db dir —
  which Nextflow stages as a symlink that `find` won't descend, so the lookup
  found nothing. The new `-s` check also catches an empty/failed download.
  (Latent since the GTDB step was added; first hit now that 2.0.4 runs reach
  this stage.)

## [2.0.4] - 2026-06-04

### Changed
- `errorStrategy` for non-retryable failures is now `finish` instead of
  `terminate`, so a single unrecoverable task lets already-running siblings
  complete rather than aborting the whole batch (ADR-0010).
- Split the GCS storage profile: `gcs` now publishes outputs to GCS only
  (HPC-safe, `-profile alpine,gcs`, local scratch workDir); the new `gcswork`
  profile carries the GCS workDir for cloud compute only (ADR-0011).
- `manifest.version` bumped to `2.0.4` so published paths and telemetry match
  the git tag.

### Fixed
- `google.project` corrected to `curatedmetagenomicdata` (was `omicidx-338300`).

## [2.0.3] - 2026-06-04

### Fixed
- RGI container tag corrected to `6.0.5--pyh05cac1d_0` (was
  `6.0.5--pyha8f3691_0`, which did not exist → `manifest unknown` → the
  `resistome` process failed at image pull and terminated the whole run).

### Documentation
- ADR-0009: retry and failure-handling policy.

## [2.0.2] - 2026-06-04

### Changed
- `rarefy_fastq` now sets explicit resources (`cpus = 2`,
  `memory = { 8.GB * task.attempt }`); previously it ran at the cluster's
  default memory.

## [2.0.1] - 2026-06-04

### Added
- Per-task `.command.out` (stdout) upload via the telemetry `afterScript`, so
  processes that report on stdout (e.g. kraken2) are no longer log-less.

### Changed
- Dockerfile synced with the metaphlan4.2.2 image recipe.

## [2.0.0] - 2026-06-03

Baseline of the 2.x line. Core metagenomic pipeline, with decisions recorded in
`docs/adr/`:

### Added
- Single base container image plus per-tool biocontainers for new tools
  (ADR-0001).
- Dual-branch profiling: full depth + rarefied (ADR-0003).
- GTDB taxonomy conversion via a vendored, `store_dir`-backed mapping table
  (ADR-0004).
- Per-sample provenance & read-accounting manifest (ADR-0005).
- Complementary read-based profiling with Kraken2 + Bracken (ADR-0006).
- Resistome profiling with RGI against CARD (ADR-0007).
- Per-sample post-decontamination FastQC (ADR-0008).

### Notes
- HUMAnN functional profiling is deferred pending MetaPhlAn/HUMAnN version
  alignment (ADR-0002).

[2.2.3]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.2.2...2.2.3
[2.2.2]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.2.1...2.2.2
[2.2.1]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.2.0...2.2.1
[2.5.0]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.4.4...2.5.0
[2.4.0]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.3.2...2.4.0
[2.3.2]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.3.1...2.3.2
[2.3.1]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/793996b...2.3.1
[2.0.7]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.0.6...2.0.7
[2.0.6]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.0.5...2.0.6
[2.0.5]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.0.4...2.0.5
[2.0.4]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.0.3...2.0.4
[2.0.3]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.0.2...2.0.3
[2.0.2]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.0.1...2.0.2
[2.0.1]: https://github.com/seandavi/curatedMetagenomicsNextflow/compare/2.0.0...2.0.1
[2.0.0]: https://github.com/seandavi/curatedMetagenomicsNextflow/releases/tag/2.0.0
