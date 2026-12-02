# Agent Guide

## Scope
- Repo combines a legacy Flask app (`app/`, Python 2.7) with the REST API
  (`app_v1/`, Python 3.6) and the tool runners in `v2/`, deployed to `/opt/v2`.
- Several Python versions coexist: 2.7 (legacy stack, `mirna_processing.py`),
  3.6 (`app_v1`, DMISO, most tool runners), 3.11 (miRmap 2 only).

## Python Version Guidance
- `v2/mirna_processing.py` runs under `python2.7` and MUST stay 2.7-compatible
  (no f-strings, no `exist_ok=True`, no `subprocess.run`).
- `v2/mirna_predicting.py` is invoked as `python3.6` (every tool except miRmap)
  and `python3.11` (miRmap only), so it must import cleanly under both.
- All of `v2/*.py` must be ASCII, or carry a PEP 263 encoding declaration on
  line 1–2 — Python 2.7 raises `SyntaxError` otherwise. Enforced by
  `v2/tests/test_source_encoding.py` and the `.githooks` pre-commit hook
  (`git config core.hooksPath .githooks`).
- miRmap is **miRmap 2**, pip-installed into python3.11 site-packages. miRmap 1.x
  is gone from the image. `mirna_predicting.py` strips `/opt/miRmap/src` from
  `sys.path` under Python 3 so the stale 1.x source cannot shadow it.
- DMISO runs via the `/usr/local/bin/dmiso` wrapper, which execs
  `python3.6 /opt/DMISO/DMISO-main/dmiso.py`.

## Containers & Docker
- Base image file: `isotar-base.Dockerfile` (slow apt installs, Python 3.6 and
  3.11 built from source, miRmap 2). Its tag must match the `FROM` in `Dockerfile`.
- Final image file: `Dockerfile` (tool setup, app setup).
- Build sequence:
  - `docker build -t frankfeng78/isotar-v2-base:0.2.x -f isotar-base.Dockerfile .`
  - `docker build -t frankfeng78/isotar-v2:"$(cat VERSION)" --build-arg VERSION="$(cat VERSION)" -f Dockerfile .`
- Releases are cut with `scripts/release.sh <major|minor|patch|X.Y.Z>`; it
  refuses to run with uncommitted *tracked* changes (untracked files are fine).
- `app_v1/reference_mapping.db` is a Git LFS file (`.gitattributes`). Build only
  from a checkout where `git lfs pull` fetched it: `head -c 15` must print
  `SQLite format 3`, not an LFS pointer — a pointer gets baked into the image
  and every gene-name / TargetScan lookup silently finds nothing.
- `core.hooksPath` is `.githooks`, so Git LFS's hooks (`pre-push`,
  `post-checkout`, `post-commit`, `post-merge`) live there next to
  `pre-commit`; without `pre-push` a push sends the pointer but not the DB.
- The build host must hold the per-species TargetScan datasets
  (`tools/TargetScan/Datasets/<genome>/3utr`, gitignored, from
  `scripts/build_targetscan_species_datasets.sh`). Image 0.3.36 was built
  without them, so TargetScan fails for `mmu`/`dme`/`dre`/`cel`.

## Paths & Data
- 3' UTR datasets: `/opt/reference_files/<code>_<assembly>_3UTRs.fasta`
  (e.g. `hsa_HG19_only_3UTRs.fasta`, `hsa_HG38_only_3UTRs.fasta`), shipped from
  `v2/opt/reference_files/`.
- lncRNA datasets: `/opt/reference_files/<code>_<assembly>_lncRNAs.fasta`. These
  are NOT committed — build them with `scripts/build_lncrna_references.sh`.
  `app_v1/lncrna_reference.db` (committed) is built from them by
  `reference_mapping/build_lncrna_db.py`: `lncrna_reference` (transcript ->
  gene) and `lncrna_gene` (gene -> symbol, description; hg19 borrows hg38's).
  `validate_lncrna_targets` accepts transcript ids, gene ids and gene symbols
  (case-insensitive via `lncrna_gene`; a symbol naming several genes selects
  all) and returns `resolved`, the ids written to `targets.txt`: symbols become
  their gene ids, which `filter_lncrna_fasta` already matches per header. Each
  result carries `matched_by` (`transcript`|`gene`|`symbol`), `genes`,
  `symbol`, `transcript_count`, `reason`; the job records them as
  `target_resolution`. Only ~7,000 of 36,000 hg38 lncRNA genes have a symbol.
- miRNA metadata: `/opt/resources/` (`ISOTAR_RESOURCES_DIR`). Human is the
  un-prefixed `mature_pre_mirna_ext.json`; other species are
  `<code>_mature_pre_mirna_ext.json`, resolved at runtime from the miRBase
  prefix in the miRNA id.
- TargetScan datasets live under `/opt/TargetScan/Datasets`, copied in by
  `ADD tools /opt/` from `tools/TargetScan/Datasets/` (gitignored, so not in the
  repo). TargetScan reads THESE, never `/opt/reference_files` — its 3' UTR
  boundaries differ, so swapping references changes what it predicts rather than
  extending it (on hsa-miR-21-5p only 33% of shared transcripts have the same
  UTR length; the two references agree on 70% of genes).
  - `Datasets/3utr/` is human and serves both `hg19` and `hg38`.
  - `Datasets/<genome>/3utr/` is per species, built by
    `scripts/build_targetscan_species_datasets.sh` (~469 MB download, ~4.3 GB on
    disk). Each is 64 parts split on gene boundaries — the shipped human
    splitter's fixed 37,212 lines only works because human is exactly 84 rows
    per gene (mouse is 52, fly 27, worm 6, zebrafish 1). Worm's file has an
    extra `Wormbase Gene ID` column, so the builder takes columns 1,5,6 there
    instead of 1,4,5; picking wrong still yields three fields and matches
    nothing, which the builder's column guard now catches.
  - `Datasets/bln_bins/` is human-only. `targetscan_70_BL_bins.pl` cannot be run
    in the image (needs `Statistics::Lite`, not installed), so other genomes get
    a flat bin table derived from script 1's output — see `_write_flat_bins`.
- TargetScan runs for `hg19`, `hg38`, `mmu`, `dme`, `dre`, `cel` only, and the
  API returns 400 for the rest — `rno`/`cfa`/`mml`/`ptr`/`mdo` have no
  TargetScan release at all. It needs an identifier it can map back to RefSeq.
  The map is the `enst_refseq` table in `app_v1/reference_mapping.db`, keyed by
  assembly (`GRCh37`, `GRCh38`, `GRCm38`, `Release6`, `GRCz11`, `WBcel235`) —
  ENST, ENSMUST, FBtr, ENSDARG and worm Entrez gene ids from Ensembl BioMart,
  curated `refseq_mrna` only. Worm's TargetScan id (`171687.1`) is the Entrez
  gene id plus TargetScan's per-gene counter; the counter is stripped like a
  version, so worm maps at gene level (1.24 RefSeq per hit), as zebrafish's
  ENSDARG gene ids do. TargetScanWorm 6.2 still serves its 5.2 data (worm did
  not change after 5.2), hence the `worm_52` download path.
  No script builds `enst_refseq`. Ensembl's fly RefSeq cross-references link
  some FlyBase transcripts to MOUSE accessions (FBtr0070161 -> NM_153406, mouse
  Specc1l), so `Release6` reported mouse genes as fly TargetScan targets;
  `reference_mapping/clean_enst_refseq.py` removed those 5,026 rows (organism
  decided by NCBI gene2ensembl and `gene_mapping`, never by Ensembl).
  `enst_refseq` is exact twins only, and a quarter of the human transcripts
  TargetScan scans have none (its representative transcript is often an
  Ensembl model RefSeq never mirrored; EZH2's is ENST00000478654), so their
  hits used to vanish. `targetscan_transcript (build, transcript, gene)` (from
  TargetScan's `Gene_info.txt`, `reference_mapping/build_targetscan_transcripts.py`;
  GRCh37/GRCh38/GRCm38/Release6) lets `parse_result._add_gene_fallback` map a
  twinless transcript to its gene's RefSeq records, minus those whose own
  twin TargetScan scanned (they already carry its verdict). Do not widen
  twins themselves: the old symbol join did, and inflated TargetScan ~4.8x.
- `gene_mapping` in `app_v1/reference_mapping.db`: one row per protein-coding
  RefSeq record (NM_ and XM_) of each 3' UTR reference, `UNIQUE (species,
  raw_id)`; columns `species` (`hsa_hg38`, `hsa_hg19`, `mmu`, ... = the job's
  genome, `hsa_`-prefixed for human), `raw_id` (unversioned), `refseq_version`,
  `symbol`, `genename`, `ncbi_gene_id`, `ensembl_gene`, `ensembl_transcript`,
  `match_level` (`transcript` | `gene_id` | `symbol` | `none`; only
  `transcript` names a matching Ensembl transcript). Look names up WITH the
  species (`_load_gene_info(gene_ids, genome)`): the old species-blind lookup
  gave fly/zebrafish TargetScan hits human or mouse names and hid the bugs
  above. Symbol lookups rely on the `(species, symbol COLLATE NOCASE)` index.
  `ensembl_lookup (species, ensembl_id, kind, raw_id)` (WITHOUT ROWID, rebuilt
  with gene_mapping) resolves Ensembl ids: a gene id (ENSG/FBgn/WBGene) lists
  every RefSeq isoform of the gene, a transcript id (stored unversioned;
  WormBase names like `2L52.1a.1` kept whole) only its exact RefSeq twin.
  Check `mapping_source.schema >= 2` before querying it.
- Gene targets resolve in ONE place, `app_v1/target_resolver.py` (`_resolve`),
  shared by `/api/v1/targets/validate` and job submission so they cannot
  disagree: symbol or Ensembl gene id -> every RefSeq isoform of the gene;
  Ensembl transcript id -> its exact twin or invalid (never widened to the
  gene); RefSeq accession -> itself (API only; the website offers symbols and
  Ensembl ids). Submission passes accessions through unchecked, validation
  requires them in `gene_mapping`. Jobs record `target_resolution`. Large
  isoform counts are real (BRCA1: 368 curated NMs in hg38).
  `mapping_source` holds provenance; its `version` is recorded in each job's
  `job.json` as `reference_mapping_version`.
- To update it: `reference_mapping/refresh_gene_mapping.py` (replaces only
  `gene_mapping`, from `reference_mapping/refseq_mapping/*.tsv.gz`; sources in
  `refseq_mapping/SOURCES.txt`), then `clean_enst_refseq.py`, then
  `build_targetscan_transcripts.py` (it checks its rows against
  `enst_refseq`). Never
  `build_db.py`: it recreates the DB from scratch and drops `enst_refseq`.
  Result DBs cache gene labels, so rebuild them afterwards (bump
  `result_db.SCHEMA_VERSION`, run `python3.6 -m app_v1.result_indexes`).
- Jobs live under `ISOTAR_JOB_DIR` (`/opt/out/jobs`), one directory per job.

## Job Execution
- A job is a directory: `job.json` (meta + status), `mirna.fa`, optional
  `targets.txt`, and `output/` (raw tool files + `progress.json`).
- `v2/mirna_processing.py` generates the miRNA FASTA, including isomiR variants
  (`-m <pos>:<from>|<to>` modifications, `-s left|right` precursor shift).
- `v2/mirna_predicting.py` runs tools based on `-t`, against the pool named by
  `-tt` (`gene` | `lncrna`), optionally narrowed by `-tf targets.txt`.
- Parallel branch uses multiprocessing `pool.map` with wrapper functions.
- `app_v1` runs the tools as two subprocess groups per pool (python3.6 tools,
  then python3.11 miRmap). One group failing must not discard the other's
  results — failures land in `job.json`'s `tool_errors`, and the job only fails
  when every group failed.
- Three workflows: `mir-target` (gene pool), `mir-lncrna` (lncRNA pool,
  TargetScan rejected), `mir-network` (both pools into `output/gene/` and
  `output/lncrna/`, then joined into a tripartite graph).
- Demo jobs (`app_v1/demo_jobs.py`): `<jobs_dir>/demo_jobs.json` maps each
  workflow to one succeeded job, maintained with `python3.6 -m app_v1.demo_jobs
  mark|unmark|list` inside the container. `GET /api/v1/jobs/demo` lists them
  (dead or unfinished entries skipped), a demo job's status carries
  `"demo": true`, and DELETE / kill / enrichment POST / verification POST on
  it return 409 via `_demo_refusal` (shared by every visitor; enrichment and
  verification write into the job dir). Run enrichment and verification once
  before marking. The registry is per server, never hard-coded in the frontend.
- Enrichment (`POST …/enrichment`) is a Celery task on its own queue
  (`ISOTAR_ENRICHMENT_QUEUE`, worker `app_v1_enrichment_worker`), so it never
  holds the single API worker or waits behind prediction jobs; its state is
  `enrichment_status.json` in the job dir (`app_v1/enrichment_status.py`), and
  the frontend polls `GET …/enrichment`.
- Results are indexed by the worker: `run_job`'s last step (`indexing`,
  `app_v1/result_indexes.py`) builds and caches `result.db` (gene pool) /
  `lncrna_result.db` (lncRNA pool) / `network.db` in the output directory,
  plus a flat `predictions.csv` / `lncrna_predictions.csv`, before the job is
  marked succeeded. The `/result` route still builds lazily as a fallback
  (older jobs, a failed index); a request-path build holds the single API
  worker and can outlive the frontend proxy's 30 s cap, so after a schema
  bump rebuild existing jobs with `python3.6 -m app_v1.result_indexes`.
  Both keep one row per (miRNA record, target, tool): the WT and each
  shifted/modified variant are separate records (`app_v1/sequence_ids.py`),
  never merged, so `query_genes()` defaults to the WT view and
  `compare_genes()` classifies targets as shared/gained/lost/changed. The
  schema is stamped in `PRAGMA user_version` (`result_db.SCHEMA_VERSION`,
  now 4 -- same tables as 3, bumped so every job re-parses TargetScan with
  the gene fallback; `network.db` carries the same version, since it caches
  the gene edges); an older cached file is rebuilt from the raw tool output on next
  access, and one that cannot be rebuilt still reads, with null Ensembl ids.
- `gene_info` (schema 3) carries `ensembl_gene` / `ensembl_transcript` per
  target, and they are in every `/result` row and both CSVs. Gene pool: from
  `gene_mapping` (`result_db._load_gene_info` returns a 4-tuple; read it with
  `info_of`, which pads 2-tuples). lncRNA pool: the transcript itself plus its
  gene, symbol (`gene_label`) and description (`gene_name`) from
  `lncrna_reference.db`'s `lncrna_gene` table (`lncrna_gene_info`); before
  schema 3 an lncRNA's `gene_label` was its transcript id. The frontend shows
  label + Ensembl ids and hides the RefSeq `gene_id` (kept in the CSV).

- Runtime estimate (`app_v1/runtime_estimate.py`, `POST /api/v1/jobs/estimate`):
  tools run sequentially (total = sum), each split across cores
  (t ~ cores**-0.8), per mirna.fa record (WT + variants), and a target filter
  (`targets` / `restrict_to_pairs`+`pairs`) makes everything seconds except
  TargetScan (scans its own dataset regardless). Per-tool seconds are the
  median per-sequence, per-REF_CORES timing from finished jobs' progress.json
  (`History`, keyed by genome/pool/filtered/tool, >= 2 samples, cached 10 min
  per BASE_DIR), else `DEFAULT_SECONDS` (testers' genome-wide hg38 runs on 3
  cores). Rough by design; queue wait excluded.

## Literature Verification (app_v1/verification/)
- Checks a succeeded `mir-network` job's triplets (pair x bridge miRNA) against
  PubMed: three evidence tiers per arm (tissue cancer terms / any cancer / bare
  symbols), a same-paper query, a roll-up, then an optional model read of the
  hits. Validated design from the isotar-justification repository; the query
  terms in `pubmed.py` are the cache key, so changing one invalidates that arm.
- Runs on its own Celery queue (`ISOTAR_VERIFICATION_QUEUE`, worker
  `app_v1_verification_worker` with `--concurrency=1`): that one process is the
  NCBI rate limit. Progress/results in `<job>/verification/`; shared caches in
  `ISOTAR_VERIFICATION_DIR` (`pubmed_cache.db`, `verdicts.db`).
- `python3.11` is built against a private OpenSSL whose openssldir holds no CA
  certificates; the Dockerfile symlinks the system bundle into it and sets
  `SSL_CERT_FILE`/`SSL_CERT_DIR`. Without that every HTTPS call from
  python3.11 fails `CERTIFICATE_VERIFY_FAILED` while python3.6 is fine, and
  the model review fetches nothing. A hit that cannot be fetched or classified
  is written as a `not_read` verdict with the reason; a run that read nothing
  exits 5 and the review is reported `failed`, never `succeeded`.
- `llm_review.py` is the only part that runs under `python3.11` (Anthropic SDK,
  `requirements-py311.txt`); it talks to the gateway in `ANTHROPIC_BASE_URL`
  with `ANTHROPIC_AUTH_TOKEN`. Everything else is stdlib 3.6 and must stay so.
- lncRNAs are ENST ids in the network; `symbols.py` maps them to HGNC symbols via
  `lncrna_reference.db` + `app_v1/lncrna_symbols.tsv` (built from the Ensembl
  GRCh38 ncRNA dump by `reference_mapping/build_lncrna_symbols.py`). Only ~20%
  of hg38 lncRNA genes carry a symbol; the rest are `unsearchable` on two arms,
  never "unsupported".
- `NCBI_API_KEY` must never reach logs or error messages (`PubMedError` carries
  only the endpoint and the public term).
- `.env.template` documents every variable (secrets blank); a filled `.env` is
  git-ignored and passed with `docker run --env-file .env`. Keep the template in
  step with the README env table when adding a variable.
- Tests: `python3 -m unittest v2.tests.test_verification` (pure parts, no network).

## Common Issues
- DMISO wrapper must preserve args; call the script directly if needed.
- `subprocess.run` isn't available in Python 2; ensure a shim exists where used
  on the 2.7 path.
- PITA needs a working `RNAddG4` accessibility binary — if it produces no
  output, `dGopen` collapses and predictions over-predict by 20–40x. The parser
  raises rather than returning silently wrong results
  (`scripts/rebuild_RNAddG4.sh`). Each PITA run also needs a private cwd.
- TargetScan ignores the supplied FASTA and reads its own precomputed datasets,
  so it cannot run against the lncRNA pool, and it only supports the genomes it
  ships data for (see Paths & Data).
- TargetScan fails SILENTLY on a species mismatch. `targetscan_70.pl` skips every
  UTR row whose species id is absent from the miRNA file, so a wrong id gives an
  empty result and exit 0 — not an error. Two places must agree with the job's
  genome: the species list written by `targetscan_prep` (the shipped
  `miR_Family_Info` is TargetScan's VERTEBRATE set, so a fly seed can match it
  and come back as 9606 — the genome's own taxon is always unioned in), and the
  `species_id` row filter in `parseTargetScanResults`. Filtering mouse output at
  9606 returns 0 targets rather than erroring, because a mouse alignment
  contains human rows.
- Filenames carry the miRNA variant tag (`<mirna>,<variant>_<tool>_results.txt`);
  sanitize before handing them to tools that choke on the punctuation.

## Testing
- `v2/tests/` is plain `unittest`, no `__init__.py` (implicit namespace package).
  Run from the repo root by naming modules; `unittest discover` will not work:
  - `python3 -m unittest v2.tests.test_parse_result`
  - `python3 -m unittest $(ls v2/tests/test_*.py | sed 's|/|.|g; s|\.py$||')`
- Modules importing `app_v1` need Flask/Celery present, otherwise they error at
  import time.

## Expectations
- Prefer minimal changes, keep legacy behavior.
- Avoid upgrading libraries unless required for compatibility.
- Keep `CLAUDE.md` and `AGENTS.md` identical — they are two copies of this file.
