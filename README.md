# isoTar-v2

A microRNA (miRNA) target prediction platform that runs six computational tools in parallel and aggregates results into a searchable database. Supports canonical miRNA sequences as well as isomiR variants (modified, shifted, or truncated).

## Overview

isoTar-v2 accepts a miRNA identifier (or a raw custom sequence) plus optional
sequence modifications, generates the corresponding FASTA, and dispatches
prediction jobs to any combination of six tools. Jobs are processed
asynchronously via Celery. Results are stored in SQLite and exposed through a
REST API with pagination, sorting, and keyword filtering.

Three workflows share the same job machinery — see [Workflows](#workflows).

## Architecture

```
Client
  └── HTTP :8080
        └── Nginx (reverse proxy)
              ├── /api/v1/*  →  Gunicorn :5001  (app_v1 — Python 3.6)
              └── /*         →  Gunicorn :5000  (legacy app — Python 2.7)

app_v1 (Flask + Celery)
  └── run_job task
        ├── python2.7  mirna_processing.py   (FASTA generation)
        └── per target pool, two independent subprocess groups:
              ├── python3.6   mirna_predicting.py  (all tools except miRmap)
              └── python3.11  mirna_predicting.py  (miRmap 2 only)

Supervisor manages: nginx, rabbitmq, gunicorn (legacy), app_v1 gunicorn, and
three app_v1 Celery workers: jobs, enrichment (own queue) and literature
verification (own queue, one process)
```

A job is a directory, not a database row: `$ISOTAR_JOB_DIR/<job_id>/` holds
`job.json` (metadata + status), `mirna.fa`, an optional `targets.txt`, and
`output/` with the raw per-tool files and `progress.json`. The two tool groups
run independently — if one fails the other's results are kept, and the failure
is recorded in `job.json` under `tool_errors`. A job is only marked `failed`
when *every* group failed.

The worker parses the raw tool output as the job's last step (`indexing`)
and caches `output/result.db` (plus a flat `predictions.csv`) before marking
the job succeeded; `/result` builds it only as a fallback, for older jobs or a
failed index (see [Warming up result indexes](#warming-up-result-indexes)).
The WT and each shifted/modified variant of a miRNA are separate records in
`mirna.fa`, every tool runs once per record, and `result.db` keeps their hits
apart: `/result` shows the WT records by default and can show any record or
compare a variant against its WT. A cached database written by an older
schema is rebuilt on the next call (`result_db.SCHEMA_VERSION`).

## Prediction Tools

| Tool | Version | Method |
|------|---------|--------|
| miRanda | 3.3 | Seed-based thermodynamic scoring |
| miRmap | 2.x | Comprehensive thermodynamic model (pip-installed, runs under Python 3.11) |
| RNAhybrid | 2.1.2 | RNA–RNA interaction energy |
| PITA | v6 | Position-and-context-dependent ddG scoring |
| TargetScan | 7.0 | Seed match + conservation scoring |
| DMISO | — | Deep learning (TensorFlow/Keras) |

## Workflows

Every job carries a `workflow` field selecting which target sequence pool the
tools are scored against. It defaults to `mir-target`.

| `workflow` | Target pool | Notes |
|------------|-------------|-------|
| `mir-target` | gene 3′ UTRs | The default. One miRNA per job. |
| `mir-lncrna` | lncRNA transcripts | One miRNA per job. TargetScan is rejected with HTTP 400 — it ignores the supplied FASTA and reads its own precomputed 3′ UTR datasets. |
| `mir-network` | **both** pools | A list of miRNAs (max `ISOTAR_MAX_NETWORK_MIRNAS`) plus optional ceRNA `(gene, lncRNA)` pairs with correlation magnitudes, joined into a tripartite gene ↔ miRNA ↔ lncRNA graph and scored. |

A `mir-network` job runs each pool into its own output subdirectory
(`output/gene/`, `output/lncrna/`), each with its own `progress.json`; the API
merges them for `GET /jobs/<id>`. Because there is no single result set at the
top level, `GET /jobs/<id>/result` **requires** a `pool` parameter for these
jobs, and the graph itself is served by `GET /jobs/<id>/network`.

## Supported Genomes / Species

| Code | Species | TargetScan |
|------|---------|:----------:|
| `hg19` | Human (GRCh37) | yes |
| `hg38` | Human (GRCh38) | yes |
| `mmu` | House mouse (GRCm38) | yes |
| `rno` | Norway rat (RGSC6/rn6) | — |
| `dre` | Zebrafish (GRCz11) | yes |
| `dme` | Fruit fly (Release 6) | yes |
| `cel` | Roundworm (WBcel235) | yes |
| `cfa` | Dog (CanFam3.1) | — |
| `mdo` | Gray short-tailed opossum (MonDom5) | — |
| `mml` | Rhesus macaque (Mmul_8.0.1) | — |
| `ptr` | Chimpanzee (Pan_tro3.0) | — |

Five of the six tools run on every genome above. **TargetScan is the exception**:
it ignores the supplied FASTA and scores against its own precomputed 3′ UTR
alignments, so it only runs where TargetScan publishes a dataset whose
identifiers can be mapped back to RefSeq. Requesting it for any other genome
returns HTTP 400; rat, dog, opossum, macaque and chimpanzee have no TargetScan
release at all. Roundworm's TargetScan identifiers name a gene rather than a
transcript, so each worm hit is reported against every RefSeq transcript of its
gene (1.24 on average), as zebrafish's already are. Its per-species datasets are
not committed — build them with `scripts/build_targetscan_species_datasets.sh`
(~469 MB download, ~4.3 GB in the image).

3′ UTR references ship in the repo under `v2/opt/reference_files/` and land at
`/opt/reference_files/<code>_<assembly>_3UTRs.fasta` in the image. The lncRNA
references (`*_lncRNAs.fasta`, needed by the `mir-lncrna` and `mir-network`
workflows) are **not** committed — build them from the Ensembl ncrna dumps with
`scripts/build_lncrna_references.sh`.

`app_v1/lncrna_reference.db` *is* committed and is built from those FASTAs by
`python3 reference_mapping/build_lncrna_db.py`. It holds two tables:

| Table | Columns | Used for |
|---|---|---|
| `lncrna_reference` | `species, transcript_id, gene` (unversioned ids) | validating lncRNA targets and pair lncRNAs; transcript → gene |
| `lncrna_gene` | `species, gene, symbol, description` (PK `species, gene`) | labelling miR-LncRNA results (`lncrna_reference.lncrna_gene_info`) |

`lncrna_gene` comes from the headers' `gene_symbol:` / `description:` fields
(the `[Source:…]` tag dropped). The GRCh37 dump has neither, so `hsa_hg19`
genes take hg38's (Ensembl gene ids are stable across assemblies), then
`app_v1/lncrna_symbols.tsv`'s. Symbols are sparse outside human, mouse, rat,
fly and worm: 7,050 of 36,439 hg38 genes, 9,620 mouse, none for opossum.

## Versioning

The current version lives in the [`VERSION`](VERSION) file (Semantic Versioning)
and drives the `frankfeng78/isotar-v2` image tag, the `vX.Y.Z` git tag, and the
`/api/v1/version` endpoint. Changes are recorded in [`CHANGELOG.md`](CHANGELOG.md).

Cut a release (bumps `VERSION`, updates the changelog, commits and tags):

```bash
scripts/release.sh patch     # or: minor | major | 0.3.0
```

Check what a running container reports:

```bash
curl -s http://localhost:8080/api/v1/version
# {"name":"isotar-v2-backend","version":"0.3.42"}
```

## Docker Build

`app_v1/reference_mapping.db` (~160 MB) is stored with **Git LFS**, so build
only from a checkout where LFS has fetched it. Without LFS the checkout holds a
~130-byte pointer file instead, the image ships it, and every gene-name and
TargetScan lookup silently finds nothing.

```bash
git lfs install                 # once per machine
git lfs pull                    # fetch LFS files in an existing clone
# Must print "SQLite format 3", not "version https://git-lfs...":
head -c 15 app_v1/reference_mapping.db; echo
```

The per-species TargetScan datasets (`tools/TargetScan/Datasets/<genome>/3utr`)
are not in git either. The build host must have them (built by
`scripts/build_targetscan_species_datasets.sh`), or the image can run
TargetScan for human only and fails it for `mmu`, `dme`, `dre` and `cel`.

```bash
# Step 1 — base image (Ubuntu 16.04; Python 3.6 and 3.11 compiled from source,
# build tools, miRmap 2). Must match the FROM tag in Dockerfile.
# Only needed once or when base dependencies change
docker build -t frankfeng78/isotar-v2-base:0.2.3 -f isotar-base.Dockerfile .

# Step 2 — final production image (stamp the version into the image)
docker build -t frankfeng78/isotar-v2:"$(cat VERSION)" \
  --build-arg VERSION="$(cat VERSION)" -f Dockerfile .
```

## Running

For installing isoTar on your own server, with the web interface or the
backend alone, see [INSTALL.md](INSTALL.md). `docker-compose.yml` in this
repository pulls a matching pair of backend and frontend images. The
developer shortcut for the backend alone:

```bash
cp .env.template .env        # fill in NCBI and gateway credentials (optional)
docker run -d \
  --name isotar \
  -p 8080:8080 \
  --env-file .env \
  -v /path/to/jobs:/opt/out/jobs \
  frankfeng78/isotar-v2:"$(cat VERSION)"
```

The API is available at `http://localhost:8080/api/v1/`.

The commands below name the container `isotar`, as above. With
`docker-compose.yml` it is `isotar-v2-backend`: substitute your container's
name.

### Warming up result indexes

Finished jobs cache their result databases (`result.db`, `lncrna_result.db`,
`network.db`) in their output directory. New jobs build them in the worker
before they are marked succeeded. Jobs that finished before that step existed,
or that were cached by an older schema, are rebuilt on their first `/result`
call instead, which for a large job can take longer than the frontend proxy
allows and holds the API worker meanwhile. After deploying a release that bumps
the result schema, rebuild them ahead of time from inside the container:

```bash
docker exec -w / isotar python3.6 -m app_v1.result_indexes --dry-run   # list stale indexes
docker exec -w / isotar python3.6 -m app_v1.result_indexes             # rebuild them, newest job first
docker exec -w / isotar python3.6 -m app_v1.result_indexes --since 30  # only jobs finished in the last 30 days
docker exec -w / isotar python3.6 -m app_v1.result_indexes --job <id>  # one job (repeatable)
```

It prints one line per index with the build time and ends with the slowest
build, runs as its own process (the API keeps serving), and writes each database
atomically, so it is safe while the server is up. Exit code 1 means at least one
index failed; the line names the job and the error.

### Demo jobs

The site can offer one finished job per workflow as a demo ("View demo results"
on the frontend's home page), so a visitor sees a complete miR-Target,
miR-LncRNA or miR-Network result before running anything. Submit the three jobs
as usual (`scripts/submit_demo_jobs.sh` posts a ready-made set:
hsa-let-7a-5p with a seed edit, hsa-miR-101-3p with 6:U|A, and a miR-101-3p
ceRNA network pairing documented miR-101 targets with well-known lncRNAs, with
the frontend's illustrative example correlations, plus GAPDH as a negative
control, and prints the follow-up commands), let them
finish, run enrichment (and, for the network job, literature verification with
model reading) on them once, then register them from inside the container.

The script runs from a checkout (`scripts/submit_demo_jobs.sh [API_BASE]
[WORKFLOW...]`, API_BASE defaulting to `http://localhost:8080`; name one or
more workflows to submit only those, e.g. to replace one demo; needs curl and
python3) or from the image alone, which ships it as `/opt/scripts/submit_demo_jobs.sh`. Set
`ISOTAR_CONTAINER` to your container's name so the commands it prints can be
pasted as they are:

```bash
# compose: the backend port is not published, but the frontend proxies /api/v1
ISOTAR_CONTAINER=isotar-v2-backend scripts/submit_demo_jobs.sh http://localhost:9501
# or with no checkout, from inside the backend container
docker exec -e ISOTAR_CONTAINER=isotar-v2-backend isotar-v2-backend bash /opt/scripts/submit_demo_jobs.sh
```

Registering takes one job id per call:

```bash
docker exec -w / isotar python3.6 -m app_v1.demo_jobs mark <job_id>       # one per workflow; replaces the previous one
docker exec -w / isotar python3.6 -m app_v1.demo_jobs list                # registry and whether each job is served
docker exec -w / isotar python3.6 -m app_v1.demo_jobs unmark mir-network  # by workflow or job id
```

The registry is `demo_jobs.json` in the job directory, so it survives image
upgrades and is empty on a fresh server; the frontend hides the menu until
something is registered. A demo job is shared by every visitor, so the API
refuses to delete, kill, enrich or verify it (HTTP 409, see
[Demo jobs](#demo-jobs-1) in the REST API) and marks it `"demo": true` in its
status; the frontend shows a banner and hides those actions. Only a succeeded
job can be marked, and a registered job that was later removed or re-run
drops out of the listing until it is marked again.

`.env.template` lists every environment variable the server reads, with the
defaults and a note on what each one changes. The two optional feature blocks
are the NCBI E-utilities credentials and the Anthropic-compatible gateway
(LiteLLM) used by the literature verification; see
[Environment variables](#environment-variables). `.env` is git-ignored.

## REST API

All endpoints are under `/api/v1`. Bodies and responses are JSON unless noted.

### Validate targets

```
POST /api/v1/targets/validate
```

Read-only pre-flight check — creates no job state. Use it to tell a user which
of their targets are unknown before they submit a job (submission rejects the
whole job if any target is unresolved).

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `targets` | string[] | yes | Up to `ISOTAR_MAX_VALIDATE_TARGETS` identifiers |
| `genome` | string | no | Species code (default `hg38`). Requesting `Targetscan` for a genome it has no dataset for returns HTTP 400 — see [Supported Genomes](#supported-genomes--species) |
| `target_type` | string | no | `gene` (default) or `lncrna` |

`gene` resolves each target to RefSeq records of the job's species
(`app_v1/target_resolver.py`, through `gene_mapping` and `ensembl_lookup`):

| Target | Example | Selects |
|--------|---------|---------|
| Gene symbol (case-insensitive) | `TP53` | Every RefSeq isoform of the gene |
| Ensembl / FlyBase / WormBase gene id (version optional) | `ENSG00000141510`, `FBgn0000017`, `WBGene00007063` | Every RefSeq isoform of the gene |
| Ensembl / FlyBase transcript id (version optional), WormBase transcript name | `ENST00000269305.9`, `FBtr0070071`, `2L52.1a.1` | Only its exact RefSeq twin; a transcript without one is invalid, with a reason suggesting its gene |
| RefSeq accession | `NM_000546` | Itself. Kept for API clients and the network pairs box; the website's miR-Target "Select Target" offers symbols and Ensembl ids only |

`lncrna` checks Ensembl / FlyBase / WormBase lncRNA transcript and gene IDs
(version optional) and lncRNA gene symbols (case-insensitive, from the
`lncrna_gene` table: the symbols Ensembl carries in its ncRNA FASTA headers,
about 7,000 of the 36,000 hg38 lncRNA genes and every mouse one). A gene id or
symbol selects every transcript of the gene; a symbol naming several genes
(alternate-locus copies) selects all of them.

```json
{
  "genome": "hg38",
  "species": "hsa_hg38",
  "target_type": "gene",
  "results": [
    { "target": "ENSG00000141510", "valid": true, "matched_by": "ensembl_gene",
      "symbol": "TP53", "refseq_count": 25, "reason": null },
    { "target": "ENST00000413465", "valid": false, "matched_by": null,
      "symbol": null, "refseq_count": 0,
      "reason": "Ensembl transcript not found, or it has no exact RefSeq equivalent; enter its gene (Ensembl gene id or symbol) to select all isoforms" }
  ],
  "valid_count": 1,
  "invalid": ["ENST00000413465"]
}
```

For `gene` targets `matched_by` is `symbol`, `ensembl_gene`,
`ensembl_transcript`, `accession`, or `null` when the target did not resolve;
`refseq_count` is how many RefSeq records it selects (TP53: 25, BRCA1: 368 —
NCBI's clinical transcript series) and `reason` why an invalid target failed.
On a database without `ensembl_lookup` (`mapping_source.schema` < 2) Ensembl
ids are invalid with a reason saying so.

For `lncrna` targets each result is `{target, valid, matched_by, genes, symbol,
transcript_count, reason}`: `matched_by` is `transcript`, `gene`, `symbol` or
`null`; `genes` lists the gene id(s) the token names; `symbol` is the gene's
symbol when known; `transcript_count` is how many transcripts the token selects
(1 for a transcript id); `reason` explains an invalid token. The response also
carries `resolved`, the ids the job would filter on (transcript and gene ids as
normalised, symbols replaced by their gene ids). Example:

```json
{ "target": "MALAT1", "valid": true, "matched_by": "symbol",
  "genes": ["ENSG00000251562"], "symbol": "MALAT1", "transcript_count": 73,
  "reason": null }
```

---

### Submit a job

```
POST /api/v1/jobs
```

Common fields:

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `tools` | string[] | yes | Tools to run: `miRanda`, `miRmap`, `RNAhybrid`, `PITA`, `Targetscan`, `DMISO` |
| `workflow` | string | no | `mir-target` (default), `mir-lncrna`, or `mir-network` |
| `genome` | string | no | Species code (default `hg38`). Requesting `Targetscan` for a genome it has no dataset for returns HTTP 400 — see [Supported Genomes](#supported-genomes--species) |
| `cores` | int | no | CPU cores (default `ISOTAR_DEFAULT_CORES`, capped at `ISOTAR_MAX_CORES_PER_JOB`) |

**`mir-target` / `mir-lncrna`** — one miRNA per job:

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `mirna_id` | string | yes | miRNA identifier (e.g. `hsa-miR-21-5p`), or a free-form label when `mirna_seq` is given |
| `mirna_seq` | string | no | Raw custom sequence (17–30 nt, `ACGTU`). Bypasses the miRBase lookup; `modifications` / `shift` do not apply, and `mirna_id` is then restricted to `[A-Za-z0-9._-]` because it flows into output filenames |
| `modifications` | string[] | no | Nucleotide substitutions, `"<pos>:<from>\|<to>"` — e.g. `"8:A\|G"` (1-based, counted on the mature sequence, or on the shifted one when `shift` is also given). `<from>` must be the base at that position: a variant that cannot be built (mismatched base, or outside 17–30 nt) is rejected with HTTP 400 giving the reason, for `variants` in network jobs too |
| `shift` | string | no | Re-cut from the precursor, `"left\|right"` — e.g. `"-2\|-3"` |
| `pre_id` | string | no | Precursor miRNA ID, for miRNAs with several precursors |
| `targets` | string[] | no | Restrict prediction to these targets. Gene symbols, Ensembl gene / transcript ids and RefSeq accessions resolve to RefSeq exactly as in [Validate targets](#validate-targets); lncRNA transcript ids, gene ids and gene symbols resolve to transcript/gene ids the same way. Any unresolved target rejects the job with HTTP 400 listing `unresolved` and a `reasons` entry per target. The job records `target_resolution` (`[{target, matched_by, symbol, refseq_count}]` for genes, `[{target, matched_by, genes, symbol, transcript_count}]` for lncRNAs) |

**`mir-network`** — a list of miRNAs across both pools:

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `mirna_ids` | string[] | yes | Up to `ISOTAR_MAX_NETWORK_MIRNAS` miRNA IDs (deduped, order preserved) |
| `pairs` | object[] | no | ceRNA pairs `{gene, lncrna, corr}`. `corr` is optional and holds `mirna_gene`, `mirna_lncrna`, `gene_lncrna` — each optional, each a magnitude `0 <= x <= 1`. Omitted correlations default to `1.0` at scoring time and are listed in `corr_defaulted` on the response. Gene symbols are resolved to RefSeq up front |
| `restrict_to_pairs` | bool | no | Scan only the pairs' own targets instead of the whole reference (default `ISOTAR_NETWORK_RESTRICT_TO_PAIRS`). Requires `pairs`. Orders-of-magnitude faster, but the job no longer leaves behind a genome-wide table |
| `pre_ids` | object | no | `{"<mirna_id>": "<pre_id>"}` — only needed for multi-precursor miRNAs |
| `shifts` | object | no | `{"<mirna_id>": "left\|right"}` |
| `modifications` | object | no | `{"<mirna_id>": ["8:A\|U", ...]}` |
| `variants` | object | no | `{"<mirna_id>": [{"shift": "-7\|1"}, {"modifications": ["8:A\|U"]}, ...]}` — superset of the two above; each spec becomes its own graph node |

Keys in `pre_ids` / `shifts` / `modifications` / `variants` must name a miRNA in
`mirna_ids`, so a typo returns 400 instead of being silently dropped.

Response `202`:
```json
{ "job_id": "<uuid>", "task_id": "<celery-task-id>" }
```

---

### Estimate a job's runtime

```
POST /api/v1/jobs/estimate
```

Takes the fields of a job submission (`workflow`, `genome`, `tools`, `cores`,
`modifications` / `shift` or `mirna_ids` / `variants`, `targets` or
`target_count`, `pairs` and `restrict_to_pairs`) and returns a rough compute
time, so the wizard can show it next to the selected tools and suggest a target
filter when it is long:

```json
{
  "workflow": "mir-target", "genome": "hg38", "cores": 3, "sequences": 2,
  "filtered": false,
  "tools": [
    {"tool": "RNAhybrid", "pool": "gene", "seconds": 21600, "basis": "history", "history_jobs": 14},
    {"tool": "Targetscan", "pool": "gene", "seconds": 360, "basis": "defaults", "history_jobs": 0}
  ],
  "total_seconds": 21960,
  "basis": "mixed"
}
```

The model (`app_v1/runtime_estimate.py`) follows how a job runs: tools run
one after another, so the total is their sum; each tool is split across the
job's cores, so it shrinks sublinearly with `cores`; every record in
`mirna.fa` (wild type plus variants, `sequences`) is predicted separately, so
time grows linearly with them; a target filter (`targets`, or
`restrict_to_pairs` with `pairs` for a network job) makes every tool finish in
seconds except TargetScan, which scans its own dataset regardless; a network
job covers both pools. Per-tool seconds come from the median per-sequence,
per-core timing of the newest finished jobs with the same genome, pool and
filter state (`basis: "history"`, at least two samples, refreshed every ten
minutes), else from built-in defaults taken from the testers' genome-wide hg38
jobs (`"defaults"`). Queue wait is not included. Unknown tool names are
skipped; a bad `workflow`, `tools` or `cores` is a 400.

---

### Get job status

```
GET /api/v1/jobs/<job_id>
```

Response includes `status` (`queued` | `running` | `succeeded` | `failed` |
`killed`) and a `progress` object showing per-tool status when the prediction
step is active. For `mir-network` jobs the two pools' progress files are merged
into one view. A job that succeeded with some tools failing carries
`tool_errors`.

A succeeded job whose `mirna.fa` lacks a requested variant carries
`warnings`: `[{code: "variant_not_applied", mirna_id, requested, missing,
message}]`. Until submit-time validation and `mirna_processing.py --strict`,
a modification whose base did not match was skipped with only a printed
warning, so such a job ran the wild type alone (or the shift without its
modifications) yet reported success. New jobs are rejected at submission
instead, and a variant that still fails to build fails the job with the
script's reason (`app_v1/variant_check.py`).

A succeeded non-human job whose TargetScan ran on human data carries a
`targetscan_wrong_species` warning (`{code, message}`): before the per-species
TargetScan datasets (2026-08-30) every genome used the human dataset, so those
jobs' TargetScan targets are human genes; the other tools are unaffected. It is
detected from the job's own TargetScan output, which holds human transcript ids
(`ENST...`) only in that case (`app_v1/targetscan_check.py`).

Jobs submitted since the gene-mapping refresh also record
`reference_mapping_version` (the `mapping_source.version` of
`reference_mapping.db`, see [Reference mapping database](#reference-mapping-database)),
so a job's gene labels can be traced to the mapping that produced them.

---

### Query results

```
GET /api/v1/jobs/<job_id>/result
```

Returns 409 unless the job succeeded. The result database (`result.db`, or
`lncrna_result.db` for the lncRNA pool) is built by the worker as the job's last
step, `indexing`, and cached in the output directory, so this call only reads
it. A job that predates that step, or whose index could not be built, is still
built lazily on the first call; see [Warming up result
indexes](#warming-up-result-indexes) for refreshing existing jobs in bulk.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `sortBy` | `tool_count` | Sort by `tool_count` or `gene_label` |
| `ascendOrDescend` | `desc` | `asc` or `desc` |
| `offset` | `0` | Pagination offset |
| `number` | `20` | Page size (max 1000) |
| `keyword` | — | Case-insensitive substring matched against gene label, gene name, target id, Ensembl gene / transcript id, **or** tool name |
| `pool` | — | `gene` or `lncrna`. **Required** for `mir-network` jobs, rejected for any other workflow |
| `sequence` | WT records | Id of a miRNA record to show (repeatable; several give their union, a tool counted once per gene). Ids come from the response's `sequences` list |
| `view` | `genes` | `compare` classifies every target of one WT/variant pair instead (see below) |

Each row is one target: `gene_id` is the id the tools scored (a RefSeq
accession for the gene pool, an Ensembl / FlyBase / WormBase transcript for the
lncRNA pool). `ensembl_gene` / `ensembl_transcript` (result schema 3) are its
Ensembl ids: for a RefSeq target, `gene_mapping`'s (the transcript only when it
is the exact equivalent; `'|'`-joined in the rare case of several; `null` when
none); for an lncRNA, the transcript itself and its gene from
`lncrna_reference.db`. An lncRNA's `gene_label` / `gene_name` are the Ensembl
symbol and description, `null` for the many without one; `sortBy=gene_label`
falls back to `gene_id` for those. The website shows label and Ensembl ids
and leaves the RefSeq id to the CSV.

Response (`view=genes`):
```json
{
  "view": "genes",
  "sequences": [
    { "sequence": "hsa-miR-21-5p", "base_id": "hsa-miR-21-5p", "header": "hsa-miR-21-5p,WT",
      "label": "hsa-miR-21-5p", "variant": "WT", "is_variant": false, "seq": "UAGCUUAUCAGACUGAUGUUGA" },
    { "sequence": "hsa-miR-21-5p,1|0,shifted", "base_id": "hsa-miR-21-5p",
      "header": "hsa-miR-21-5p,1|0,shifted", "label": "hsa-miR-21-5p (shifted 1|0)",
      "variant": "shifted 1|0", "is_variant": true, "seq": "AGCUUAUCAGACUGAUGUUGA" }
  ],
  "selected": ["hsa-miR-21-5p"],
  "total_genes": 1500,
  "total": 42,
  "genes": [
    {
      "gene_id": "NM_000546",
      "gene_label": "TP53",
      "gene_name": "tumor protein p53",
      "ensembl_gene": "ENSG00000141510",
      "ensembl_transcript": "ENST00000269305.9",
      "tool_count": 4,
      "tools": ["DMISO", "PITA", "RNAhybrid", "Targetscan"]
    }
  ],
  "venn": {
    "sets": { "PITA": 310, "RNAhybrid": 220, "Targetscan": 180 },
    "intersections": { "PITA&RNAhybrid": 85, "PITA&Targetscan": 60 },
    "combinations": [{ "tools": ["PITA", "RNAhybrid"], "size": 85 }],
    "degrees": { "1": 420, "2": 145 }
  }
}
```

For a `mir-lncrna` job (or the `lncrna` pool of a network job) rows are keyed by
transcript ID with no gene-symbol mapping.

With `view=compare&wt=<id>&variant=<id>` (two records of the same miRNA) every
target hit by either record is classified -- `shared` (same tools), `gained`
(variant only), `lost` (WT only) or `changed` (both, different tools) -- and
the response carries `totals` per status, `tools` (per tool, how many targets
it was gained or lost on) and the page of rows:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `wt`, `variant` | — | Record ids from `sequences`, same `base_id` (400 otherwise) |
| `status` | — | Only rows with this status |
| `sortBy` | `status` | `status` (changed, lost, gained, shared, then most tools moved), `gene_label` or `delta` |
| `keyword`, `ascendOrDescend`, `offset`, `number`, `pool` | | As above |

```json
{
  "view": "compare", "wt": "hsa-miR-21-5p", "variant": "hsa-miR-21-5p,1|0,shifted",
  "total_genes": 1830, "total": 1830,
  "totals": { "changed": 120, "lost": 310, "gained": 640, "shared": 760 },
  "tools": { "miRanda": { "gained": 400, "lost": 150 }, "PITA": { "gained": 90, "lost": 210 } },
  "genes": [
    { "gene_id": "NM_021038", "gene_label": "MBNL1", "gene_name": "...",
      "ensembl_gene": "ENSG00000152601", "ensembl_transcript": null, "status": "changed",
      "wt_tools": ["PITA", "RNAhybrid", "miRanda"], "variant_tools": ["RNAhybrid"],
      "gained": [], "lost": ["PITA", "miRanda"], "delta": 2 }
  ],
  "sequences": []
}
```

"Lost" means no longer predicted by those tools, not evidence of no binding.

---

### Get the network graph

```
GET /api/v1/jobs/<job_id>/network
```

`mir-network` jobs only; 400 otherwise. Builds and caches `network.db` from both
pools, then shapes a tripartite graph.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `topGenes` | `50` | Discovery mode only — cap on top-degree genes |
| `topLncrna` | `50` | Discovery mode only — cap on top-degree lncRNAs |

With user pairs the response is in `pairs` mode and contains only the ceRNA
co-target bridges; without pairs it is a bounded `discovery` graph over the
top-degree nodes.

```json
{
  "mode": "pairs",
  "nodes": [{ "id": "NM_001234", "type": "gene", "label": "TP53", "name": "..." }],
  "edges": [{ "source": "NM_001234", "target": "hsa-miR-21-5p",
              "side": "gene", "tools": ["PITA"], "tool_count": 1 }],
  "pairs": [{ "gene": "NM_001234", "gene_input": "TP53", "gene_label": "TP53",
              "lncrna": "ENST00000...",
              "corr": { "mirna_gene": 0.9, "mirna_lncrna": 0.8, "gene_lncrna": 0.7 },
              "corr_defaulted": [], "corr_product": 0.504,
              "score": 0.130132, "score_version": 1,
              "best_bridge": { "mirna": "hsa-miR-21-5p,-7|1,shifted",
                               "score": 0.504, "is_variant": true },
              "bridges": [{ "mirna": "hsa-miR-21-5p", "is_variant": false,
                            "gene_tools": 2, "lncrna_tools": 1,
                            "consensus": 0.258199, "score": 0.130132 }],
              "bridge_mirnas": ["hsa-miR-21-5p"] }],
  "summary": { "mode": "pairs", "gene_count": 1, "mirna_count": 1,
               "lncrna_count": 1, "edge_count": 2, "pair_count": 1,
               "truncated": false, "score_version": 1,
               "tool_totals": { "gene": 6, "lncrna": 5 } }
}
```

#### ceRNA pair score (`score_version: 1`)

```
score = corr(miRNA,gene) x corr(miRNA,lncRNA) x corr(gene,lncRNA)
        x sqrt( (gene_tools / tool_totals.gene) x (lncrna_tools / tool_totals.lncrna) )
```

* **Correlations** are the caller's, as magnitudes in `0..1`. An omitted one
  contributes `1.0` and is named in `corr_defaulted`, so a pair with no
  correlation data scores on prediction consensus alone rather than scoring
  zero. Their product is reported separately as `corr_product`.
* **`tool_totals`** are the tools the job actually ran per pool — every selected
  tool on the gene side, minus TargetScan on the lncRNA side. Taken from the
  job's manifest, not hardcoded, so a species with no TargetScan release is
  scored out of 5 on the gene side instead of being capped below 1.
* **Scores are per bridging miRNA node**, in `bridges[]`, because tool counts
  live on edges and a miRNA's variants are separate nodes with their own
  support. Correlations are measured on the base miRNA and inherited unchanged
  by its variants, so within one pair `corr_product` is constant and WT-vs-variant
  differences come entirely from `consensus`.
* **The pair's `score` is the WT node's**, because a pair-level score is a claim
  about the real miRNA — an in-silico variant must not set it. It is `null` when
  WT does not bridge the pair at all; the pair is still returned, since "the
  variant bridges what WT cannot" is a result. `best_bridge` names the
  highest-scoring node either way.
* **`pairs` is sorted by `score`**, descending, with `null` scores last.

In `discovery` mode there are no user correlations, so all three default to
`1.0` and the score reduces to the consensus term. Discovery scores every
candidate before truncating to `MAX_DISCOVERY_PAIRS`, so the returned pairs are
the top-scoring ones rather than whichever the gene-major cartesian product
emitted first. Note that discovery ranks candidate targets by how many distinct
miRNA nodes hit them, which carries little signal for a single-miRNA job — the
isotar frontend therefore requires pairs and never reaches this mode.

---

### Enrichment analysis

```
POST /api/v1/jobs/<job_id>/enrichment
```

Queues `v2/enrichment_analysis.py` (gseapy/Enrichr) over a gene list as a
Celery task on its own queue (`ISOTAR_ENRICHMENT_QUEUE`, default `enrichment`,
served by the `app_v1_enrichment_worker` program) and returns at once with
`202 {job_id, status: "queued", task_id, params}`. Outputs are written into the
job directory; the previous run's reports, dotplot and cached `result.zip` are
removed first. A second POST while a run is queued or running returns `409`.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `genes` | string[] | no | Gene symbols to test. Omit to use the job's own predicted genes (every distinct symbol among its targets, collected by the task from `result.db`) — only for succeeded `mir-target` jobs (`400` otherwise; `409` if not finished) |
| `sequence` | string | no | Which of the job's records to collect genes from (an id from `/result`'s `sequences`); default the WT records. Only without `genes` |
| `organism` | string | no | Default `Human` |
| `cutoff` | number | no | Adjusted p-value cutoff (default `0.05`) |

Prefer omitting `genes`: the institutional proxy in front of the public site
rejects request bodies of a few tens of KB with `413`, and a full gene list
(44 KB for ~4,700 genes) is well past that. `params` records
`gene_source` (`job` | `request`), `sequence` and `gene_count`, which is `null`
until the task has collected a job's genes.

```
GET  /api/v1/jobs/<job_id>/enrichment           # parsed per-database reports
GET  /api/v1/jobs/<job_id>/enrichment/dotplot   # image/png
```

`GET .../enrichment` returns 404 until enrichment has been run, then
`{job_id, status, params, queued_at, started_at, finished_at, error, stderr,
databases, has_dotplot}`. Poll it while `status` is `queued` or `running`.
`databases` (`{<gene_set>: [{term, overlap, p_value, adjusted_p_value,
odds_ratio, combined_score, genes}]}`) and `has_dotplot` are filled once
`status` is `succeeded`, and empty otherwise; on `failed`, `error` says why and
`stderr` carries the tail of the script's output. The state lives in
`<job>/enrichment_status.json` (`app_v1/enrichment_status.py`). Jobs enriched
before that file existed report `succeeded`; a run that has not updated for
`ISOTAR_ENRICHMENT_STALE_SECONDS` (default 3600) reports `failed` so it can be
re-run. The task itself is capped by `ISOTAR_ENRICHMENT_TIMEOUT` (default 900 s).

---

### Literature verification (mir-network jobs)

```
GET  /api/v1/verification/config
POST /api/v1/jobs/<job_id>/verification
GET  /api/v1/jobs/<job_id>/verification
GET  /api/v1/jobs/<job_id>/verification/download   # text/tab-separated-values
```

Checks every predicted triplet of a succeeded `mir-network` job (one triplet per
ceRNA pair x bridge miRNA, ranked by pair then bridge score) against PubMed, and
optionally has a language model read the hits that could matter. Runs as a
Celery task on the dedicated `verification` queue (one process, so the whole
deployment stays under NCBI's 10 requests/second); progress and results live in
`<job>/verification/`. Human genomes only (`ISOTAR_VERIFICATION_GENOMES`).

`GET /verification/config` reports what the deployment can do:
`{enabled, llm_review_available, model, tissues, genomes, max_triplets, max_papers}`.
`enabled` is false until `NCBI_API_KEY` is set (POST then returns 503);
`llm_review_available` is false until an Anthropic-compatible gateway is
configured (POST with `llm_review: true` then returns 400).

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `tissue` | string | no | Tier 1 disease context: a preset (`lung` default, `breast`, `colorectal`, `gastric`, `liver`, `prostate`, `pancreatic`, `glioma`), `none` (tier 1 not run), or a raw PubMed boolean with `[tiab]`/`[mh]` fields |
| `llm_review` | bool | no | Also read the queued hits with the model (default `false`) |

POST returns 202 `{job_id, status: "queued", task_id, params}`; 409 while a
verification is already queued or running.

`GET .../verification` returns 404 until a verification has been started, then
the progress record `{job_id, status: queued|running|succeeded|failed, step,
arms_done, arms_total, triplets, queue_total, reviewed, error, params, ...}` with
`result` filled in once `status` is `succeeded`:

- `summary` -- `triplets`, `with_any_arm`, `with_two_arms`, `with_three_arms`,
  `same_paper_hits`, `unsearchable_lncrna`, `triplet_tier` counts, `truncated`.
- `rows` -- one per triplet, the published verification columns first:
  `id, miRNA, gene, lncRNA, triplet_tier, arms_supported, same_paper_hit,
  same_paper_url, same_paper_note`, then `<arm>_pair, <arm>_tier, <arm>_url, <arm>_note` for
  `mir_gene`, `mir_lnc`, `gene_lnc`; then the site extras `gene_id, lncrna_id,
  mirna_node, pair_score, bridge_score, bridge_is_variant`.
- `queue` -- the hits handed to the model (same-paper hits, three-arm triplets,
  two-arm triplets with a tissue-tier arm or an experimental-looking title).
- `review` -- `{status: disabled|skipped|succeeded|failed, model, queue_size,
  reviewed, cached, errors, error, verdicts: [{id, scope, pmid, verdict,
  arm_match, tissue, evidence_type, sentences, note}]}`.

How to read a row: an arm tier is keyword co-occurrence of two symbols in one
title/abstract -- `1` with the tissue's cancer terms, `2` with any cancer term,
`3` symbols only, `none` no record, `unsearchable` when the lncRNA has no HGNC
symbol (its Ensembl id never appears in abstracts). A lower tier number records
disease context, not stronger evidence, and the three arms usually come from
three unrelated papers. `triplet_tier` is `tier{worst arm}` when all three arms
hit, `partial` with one or two, `none` otherwise. `same_paper_hit` is the only
field that points at a single study naming the whole axis, and only a verdict
of `reported_interaction` with its quoted sentence says the paper reports it.
A `not_read` verdict is written by the review script itself, never by the
model: the paper could not be fetched or the model call failed, and `note`
carries the reason. A review in which nothing at all was read is reported as
`failed` with that reason, not as `succeeded` with a high `errors` count.
The miRNA is searched at family level (arm suffix dropped), so an
`opposite_arm` verdict is common and worth showing.

lncRNA symbols come from `app_v1/lncrna_symbols.tsv`, built from the Ensembl
GRCh38 ncRNA dump by `reference_mapping/build_lncrna_symbols.py` (hg19 reuses
the symbols through the assembly-stable ENSG ids). The verdict step runs
`app_v1/verification/llm_review.py` under `python3.11` with the Anthropic SDK
pointed at the gateway in `ANTHROPIC_BASE_URL`; verdicts are cached by
(PMID, scope, symbols, model) in `ISOTAR_VERDICT_CACHE`.

---

### Download results

```
GET /api/v1/jobs/<job_id>/result/download
```

Returns a ZIP archive of all raw prediction output files, the parsed
`result.db` / `lncrna_result.db` and the flat `predictions.csv` /
`lncrna_predictions.csv` (one line per record, target and tool: `sequence,
mirna, variant, gene_id, gene_label, gene_name, ensembl_gene,
ensembl_transcript, tool`) once `/result` has built them, the run inputs
(`job.json`, `mirna.fa`, `targets.txt`), and — if enrichment analysis has been
run for the job — its outputs under `enrichment/` (`gene_list.csv`, one
`*.enrichr.reports.txt` per database, and `enrichment_dotplot.png`), and — if a
literature verification has completed — its tables under `verification/`
(`verification.tsv`, `verification.json`, `triplets.tsv`, `verdicts.tsv`).
Running or re-running either after a download, or a rebuild of the parsed
result files, invalidates the cached archive, so the next download always
reflects the latest results.

---

### Kill a job

```
POST /api/v1/jobs/<job_id>/kill
```

Terminates a queued or running job.

---

### Delete a job

```
DELETE /api/v1/jobs/<job_id>
```

Removes all files and metadata for the job.

---

### Demo jobs

```
GET /api/v1/jobs/demo
```

The jobs registered with `python3.6 -m app_v1.demo_jobs mark` (see
[Demo jobs](#demo-jobs) under Running), one per workflow in the order
`mir-target`, `mir-lncrna`, `mir-network`, each with the `job.json` fields a
menu entry needs:

```json
{"demo_jobs": [
  {"workflow": "mir-target", "job_id": "…", "mirna_id": "hsa-let-7a-5p",
   "genome": "hg38", "tools": ["miRanda", "..."], "modifications": ["4:C|U"],
   "finished_at": 1764300000},
  {"workflow": "mir-network", "job_id": "…", "mirna_ids": ["hsa-miR-101-3p"],
   "genome": "hg38", "tools": ["..."], "pair_count": 9, "finished_at": 1764300000}
]}
```

A registered job that no longer exists or is not `succeeded` is left out, so
the list never points at a dead job; `[]` when nothing is registered. The status
of a demo job (`GET /api/v1/jobs/<job_id>`) carries `"demo": true`, and
`DELETE`, `POST .../kill`, `POST .../enrichment` and `POST .../verification`
on it answer `409 {"error": "demo jobs are read-only", "action": "<which>",
"hint": "..."}`: the job is shared by every visitor, and enrichment and
verification write into its directory. All `GET` routes work as for any job.

---

## Environment Variables

| Variable | Default | Description |
|----------|---------|-------------|
| `ISOTAR_JOB_DIR` | `/opt/out/jobs` | Root directory for job storage |
| `ISOTAR_LOG_DIR` | `/opt/out` | Log file directory |
| `ISOTAR_LOG_LEVEL` | `INFO` | Logging level |
| `ISOTAR_VERSION` | (build arg) | Version reported by `/api/v1/version`; falls back to the bundled `VERSION` file |
| `ISOTAR_CORS_ORIGINS` | `*` | Comma-separated allowed origins for `/api/*` |
| `ISOTAR_RESOURCES_DIR` | `/opt/resources` | Per-species miRNA metadata JSON files |
| `ISOTAR_REFERENCE_MAPPING_DB` | `<app_v1>/reference_mapping.db` | RefSeq → gene symbol / name / Ensembl mapping and TargetScan's id map ([schema](#reference-mapping-database)) |
| `ISOTAR_LNCRNA_REFERENCE_DB` | `<app_v1>/lncrna_reference.db` | lncRNA transcript/gene ID reference database |
| `CELERY_BROKER_URL` | `amqp://` | RabbitMQ broker URL |
| `CELERY_RESULT_BACKEND` | `rpc://` | Celery result backend |
| `ISOTAR_MAX_CORES_PER_JOB` | `8` | Per-job core ceiling. The API rejects `cores` values above this with HTTP 400. |
| `ISOTAR_DEFAULT_CORES` | `8` | Default `cores` value when a job submission omits it. |
| `ISOTAR_MAX_CONCURRENT_JOBS` | `4` | Celery `--concurrency` for the `app_v1_worker` — caps the number of jobs running in parallel. |
| `ISOTAR_ENRICHMENT_QUEUE` | `enrichment` | Celery queue of the enrichment worker (must match `app_supervisord.conf`) |
| `ISOTAR_ENRICHMENT_CONCURRENCY` | `2` | Enrichment runs processed at once (read by `app_supervisord.conf`) |
| `ISOTAR_ENRICHMENT_TIMEOUT` | `900` | Seconds an enrichment run may take before it is marked failed |
| `ISOTAR_ENRICHMENT_STALE_SECONDS` | `3600` | A queued/running enrichment not updated for this long reads as failed (its worker likely restarted) |
| `ISOTAR_MAX_NETWORK_MIRNAS` | `20` | Max miRNAs in a single `mir-network` job |
| `ISOTAR_MAX_VALIDATE_TARGETS` | `5000` | Max targets per `POST /targets/validate` call |
| `ISOTAR_NETWORK_RESTRICT_TO_PAIRS` | `false` | Deployment default for a network job's `restrict_to_pairs` |
| `NCBI_API_KEY` / `NCBI_EMAIL` | (unset) | E-utilities credentials for literature verification. Verification is disabled until the key is set. Never logged. |
| `ISOTAR_VERIFICATION_GENOMES` | `hg19,hg38` | Genomes a verification may run on (the search terms and lncRNA symbol table are human) |
| `ISOTAR_VERIFICATION_QUEUE` | `verification` | Celery queue of the single-process verification worker (must match `app_supervisord.conf`) |
| `ISOTAR_VERIFICATION_DIR` | `<parent of ISOTAR_JOB_DIR>/verification` | Shared caches: `pubmed_cache.db` (E-utilities responses by query) and `verdicts.db` |
| `ISOTAR_PUBMED_CACHE` / `ISOTAR_VERDICT_CACHE` | (see above) | Override either cache file's path |
| `ISOTAR_PUBMED_CACHE_DAYS` | `0` | Refetch cached PubMed answers older than this many days (`0` = keep forever) |
| `ISOTAR_PUBMED_RETMAX` | `20` | PMIDs kept per query |
| `ISOTAR_VERIFICATION_MAX_TRIPLETS` | `500` | Top-ranked triplets searched per job (`summary.truncated` says when the cap applied) |
| `ANTHROPIC_BASE_URL` / `ANTHROPIC_AUTH_TOKEN` | (unset) | Anthropic-compatible gateway (e.g. LiteLLM) and its key, read by the SDK in `llm_review.py`. Model review is offered only when the token is set. |
| `ISOTAR_VERIFICATION_MODEL` | `claude-opus-5-5` | Model name as the gateway exposes it |
| `ISOTAR_VERIFICATION_MAX_PAPERS` | `40` | Papers read by the model per job (cached verdicts are free and not counted) |
| `ISOTAR_VERIFICATION_TIMEOUT` | `3600` | Seconds allowed for the model review step |
| `ISOTAR_VERIFICATION_PYTHON` | `python3.11` | Interpreter for `llm_review.py` (needs the `anthropic` and `pydantic` packages) |
| `ISOTAR_LNCRNA_SYMBOLS_TSV` | `<app_v1>/lncrna_symbols.tsv` | lncRNA gene id -> HGNC symbol table |

## Reference mapping database

`app_v1/reference_mapping.db` (SQLite, Git LFS, `ISOTAR_REFERENCE_MAPPING_DB`)
names prediction targets, resolves gene-symbol targets, and maps TargetScan's
transcript ids back to RefSeq. Its tables:

**`gene_mapping`** — one row per protein-coding RefSeq record (`NM_` and `XM_`)
of each 3' UTR reference (605,403 rows).

| Column | Meaning |
|--------|---------|
| `species` | Reference code: `hsa_hg38`, `hsa_hg19`, `mmu`, `rno`, `cfa`, `mml`, `ptr`, `mdo`, `dre`, `dme`, `cel` (a job's `genome`, with `hsa_` prefixed for human) |
| `raw_id` | Unversioned RefSeq accession (`NM_000546`); `UNIQUE (species, raw_id)` |
| `refseq_version` | The accession.version in the reference (`NM_000546.6`) |
| `symbol` | NCBI's current gene symbol (the reference annotation's name when NCBI has no current gene) |
| `genename` | NCBI's current gene description |
| `ncbi_gene_id` | Current NCBI Gene ID (retired/merged ids followed) |
| `ensembl_gene` | Ensembl / FlyBase / WormBase gene id(s), `\|`-joined when several |
| `ensembl_transcript` | Ensembl transcript id(s), only for an exact transcript match |
| `match_level` | How `ensembl_gene` was found: `transcript` (exact twin), `gene_id` (via NCBI Gene ID), `symbol`, or `none` |

Indexes: `(species, raw_id)` (unique) and `(species, symbol COLLATE NOCASE)`,
which serves the case-insensitive symbol lookups of target validation. Only
`transcript` rows name a matching Ensembl transcript; the others are gene-level,
so several RefSeq isoforms can share one `ensembl_gene`. Gene names are looked
up with the job's species (`result_db._load_gene_info(gene_ids, genome)`), never
across species.

**`enst_refseq (build, enst, refseq)`** — TargetScan's transcript id to RefSeq
map per assembly (`GRCh37`, `GRCh38`, `GRCm38`, `Release6`, `GRCz11`,
`WBcel235`). No script builds it; `reference_mapping/clean_enst_refseq.py`
removed 5,026 `Release6` (fly) rows that mapped FlyBase transcripts to mouse
accessions, inherited from Ensembl's fly RefSeq cross-references. It holds exact
transcript twins only; a TargetScan transcript without one resolves through
`targetscan_transcript` below.

**`targetscan_transcript (build, transcript, gene)`** — every transcript in the
TargetScan dataset of `GRCh37` / `GRCh38` (the human dataset serves both),
`GRCm38` and `Release6`, with its Ensembl / FlyBase gene, from TargetScan's
`Gene_info.txt`; built by `reference_mapping/build_targetscan_transcripts.py`.
A quarter of the human transcripts TargetScan scans have no RefSeq twin (its
representative transcript of a gene is often an Ensembl model RefSeq never
mirrored: EZH2's is `ENST00000478654`), and every hit on one used to be dropped
— 1,178 of 5,040 human hit transcripts for hsa-miR-101-3p, EZH2 among them. Such
a transcript now maps to its gene's RefSeq records (through `ensembl_lookup`),
minus any record whose own twin TargetScan scanned, since that record already
has TargetScan's verdict. On hsa-let-7a-5p this takes TargetScan from 2,908 to
3,439 genes. Zebrafish and worm datasets name genes already and need no rows.

**`ensembl_lookup (species, ensembl_id, kind, raw_id)`** — Ensembl id to
RefSeq, derived from `gene_mapping` by `refresh_gene_mapping.py` (~840,000
rows), so an Ensembl id typed as a target resolves through an index.

| Column | Meaning |
|--------|---------|
| `species` | As in `gene_mapping` |
| `ensembl_id` | An Ensembl / FlyBase / WormBase **gene** id (`ENSG00000141510`, `FBgn0004034`, `WBGene00000001`), or a **transcript** id stored without its version (`ENST00000269305`, `FBtr0070071`); WormBase transcript names (`2L52.1a.1`) are names, kept whole |
| `kind` | `gene` or `transcript` |
| `raw_id` | The `gene_mapping.raw_id` it resolves to |

`PRIMARY KEY (species, ensembl_id, raw_id)`, `WITHOUT ROWID`: the key is the
table, so `(species, ensembl_id)` lookups need no second index (+37 MB instead
of +74 MB). `gene_mapping`'s `|`-joined `ensembl_gene` lists are split, one row
per gene. A gene id lists every RefSeq isoform of the gene (`ENSG00000141510`,
TP53: 25 in hg38); a transcript id lists only its exact RefSeq twin
(`ENST00000269305` -> `NM_000546`). Transcripts without a twin are absent.

**`ensembl_mapping (ensembl_id, symbol)`** — human ENST to symbol; read only by
the pre-`enst_refseq` fallback in `parse_result.py`.

**`mapping_source (key, value)`** — provenance: `version` (the NCBI Gene release
the mapping was built from), `schema` (`2` = `gene_mapping` + `ensembl_lookup`;
check it before querying `ensembl_lookup`), build time, per-file row counts, and
the `enst_refseq` cleaning note. `version` is what jobs record as
`reference_mapping_version`. `refresh_gene_mapping.py` replaces only its own
keys, so the cleaning note survives a refresh.

### Updating it

The inputs live in `reference_mapping/refseq_mapping/` — one
`<code>_<assembly>_RefSeq_mapping.tsv.gz` per reference, their builder
`build_refseq_mapping.py`, and `SOURCES.txt` (every NCBI, UCSC and Ensembl
source with its release date). Then, in order:

```bash
python3 reference_mapping/refresh_gene_mapping.py --dry-run   # build and check a copy
python3 reference_mapping/refresh_gene_mapping.py             # replace gene_mapping only
python3 reference_mapping/clean_enst_refseq.py --gene2ensembl gene2ensembl.gz
G=tools/TargetScan/Datasets/Gene_info/Gene_info.txt       # human; mouse and fly from
python3 reference_mapping/build_targetscan_transcripts.py \  # targetscan.org (see the script)
    --gene-info GRCh38=$G --gene-info GRCh37=$G \
    --gene-info GRCm38=mmu_Gene_info.txt --gene-info Release6=fly_Gene_info.txt
```

Both scripts work on a copy, check it (other tables unchanged, row counts,
`integrity_check`) and only then replace the database. **Do not run
`reference_mapping/build_db.py`**: it starts from an empty database and would
drop `enst_refseq`. Result databases store gene labels when they are built, so
after an update rebuild them (bump `result_db.SCHEMA_VERSION`, then
`python3.6 -m app_v1.result_indexes`), or existing jobs keep their old labels.

## Project Structure

```
isoTar-v2/
├── app/                        # Legacy Flask application (Python 2.7)
├── app_v1/                     # REST API v1 (Python 3.6)
│   ├── app.py                  # Flask routes and the run_job Celery task
│   ├── celery_app.py           # Celery configuration
│   ├── limits.py               # Core / concurrency limits and validation
│   ├── version.py              # Version resolution for /api/v1/version
│   ├── result_db.py            # Gene result database (build + query + Venn)
│   ├── lncrna_results.py       # Same, for lncRNA-pool results
│   ├── network_results.py      # Tripartite network graph builder
│   ├── target_resolver.py      # Gene symbol / accession → RefSeq resolution
│   ├── result_indexes.py       # Build result DBs at job end; CLI to rebuild stale ones
│   ├── sequence_ids.py         # WT vs variant identity of a job's miRNA records
│   ├── runtime_estimate.py     # POST /jobs/estimate
│   ├── enrichment_status.py    # State of a job's background enrichment run
│   ├── demo_jobs.py            # Demo-job registry and its CLI (mark / unmark / list)
│   ├── variant_check.py        # Warning: requested variant never ran (older jobs)
│   ├── targetscan_check.py     # Warning: non-human TargetScan ran on human data (older jobs)
│   ├── lncrna_reference.py     # lncRNA ID validation and normalisation
│   ├── parse_result.py         # Tool output parsers
│   ├── logger.py               # Date-rotating file logger
│   ├── verification/           # Literature verification (PubMed tiers, roll-up, model review)
│   │   ├── pubmed.py           # Query terms, rate-limited client, SQLite cache
│   │   ├── rollup.py           # Per-arm tiers -> per-triplet rows
│   │   ├── review.py           # Which hits the model reads
│   │   ├── symbols.py          # lncRNA transcript/gene id -> HGNC symbol
│   │   ├── papers.py           # Abstract / full-text fetch, sentence extraction
│   │   ├── pipeline.py         # Celery-side driver, writes <job>/verification/
│   │   └── llm_review.py       # python3.11: verdict per paper via the Anthropic SDK
│   ├── lncrna_symbols.tsv      # lncRNA gene id -> symbol (reference_mapping/build_lncrna_symbols.py)
│   ├── reference_mapping.db    # RefSeq → gene / Ensembl, TargetScan id map (Git LFS)
│   └── lncrna_reference.db     # lncRNA transcript/gene ID reference
├── v2/                         # Prediction engine scripts (run as subprocesses)
│   ├── mirna_processing.py     # miRNA FASTA generation (python2.7)
│   ├── mirna_predicting.py     # Tool orchestration and parallelism
│   ├── parse_result.py         # Result parsing library
│   ├── lncrna_ids.py           # lncRNA header/ID helpers
│   ├── targetscan_new.py       # Standalone TargetScan runner
│   ├── process_predictions.py  # Ad-hoc prediction post-processing
│   ├── enrichment_analysis.py  # Gene enrichment analysis (gseapy/Enrichr)
│   └── tests/                  # unittest suite for the v2 scripts
├── v2/opt/reference_files/     # 3' UTR FASTA files per species
├── v2/opt/resources/           # Per-species miRNA metadata JSON
├── reference_mapping/          # Sources and builders for the reference DBs
│   ├── refseq_mapping/         # gene_mapping inputs (*.tsv.gz), builder, SOURCES.txt
│   ├── refresh_gene_mapping.py # Replace gene_mapping in reference_mapping.db
│   ├── clean_enst_refseq.py    # Drop enst_refseq rows pointing at another organism
│   └── build_targetscan_transcripts.py  # TargetScan transcript -> gene (twinless fallback)
├── scripts/                    # release.sh, reference builders, submit_demo_jobs.sh, helpers
├── osc/                        # Slurm/Apptainer batch kit for OSC (see osc/README.md)
├── docker-compose.yml          # Backend + frontend, pinned image pair (see INSTALL.md)
├── INSTALL.md                  # Self-hosting guide
├── VERSION / CHANGELOG.md      # Release version and history
├── Dockerfile                  # Production image (builds on base)
├── isotar-base.Dockerfile      # Base image (Ubuntu 16.04 + Python 3.6 / 3.11)
├── .env.template               # Every env var the server reads (copy to .env, pass with --env-file)
├── app_supervisord.conf        # Supervisor process config
├── nginx.conf / app.conf       # Nginx configuration
└── CLAUDE.md / AGENTS.md       # Developer notes (kept identical)
```

## Development

### Tests

The `v2/tests/` suite is plain `unittest`. There is no `__init__.py`, so it runs
as an implicit namespace package from the repo root — name the modules
explicitly rather than using `unittest discover`:

```bash
python3 -m unittest v2.tests.test_parse_result          # one module
python3 -m unittest $(ls v2/tests/test_*.py | sed 's|/|.|g; s|\.py$||')   # all
```

Modules that import `app_v1` need Flask and Celery installed; without them they
error out at import. Everything else runs against the standard library alone.

### Git hooks and Git LFS (one-time per clone)

Install [Git LFS](https://git-lfs.com) first (`apt-get install git-lfs`, then
`git lfs install`): `app_v1/reference_mapping.db` is an LFS file (see
`.gitattributes`). Then enable the repo's hooks:

```bash
git config core.hooksPath .githooks
git lfs pull                     # if the clone predates the LFS install
```

`.githooks/` holds:

- `pre-commit` — blocks commits introducing non-ASCII bytes into `v2/*.py`
  without a PEP 263 encoding declaration (Python 2.7 otherwise fails with
  `SyntaxError: Non-ASCII character ...`). It only runs when `v2/*.py` files are
  staged. Bypass in emergencies with `git commit --no-verify`.
- `pre-push`, `post-checkout`, `post-commit`, `post-merge` — Git LFS's standard
  hooks (from `git lfs update --manual`). Because `core.hooksPath` points here,
  `git lfs install` cannot put them in `.git/hooks` itself; without `pre-push` a
  push uploads the LFS pointer but not the database. They stop with a message if
  `git-lfs` is not installed.


