# Changelog

All notable changes to the isoTar-v2 backend are documented here. This project
adheres to [Semantic Versioning](https://semver.org). Each version corresponds
to a `frankfeng78/isotar-v2` Docker image tag and a `vX.Y.Z` git tag.

New releases are cut with `scripts/release.sh <major|minor|patch>`.

## 0.3.43 - 2026-12-02

- chore(demo): network demo pairs carry the frontend's example correlations
- docs: bring README, CLAUDE/AGENTS, INSTALL and the OSC guide in line with the code
- chore(deploy): pin images to backend 0.3.42 and frontend 0.2.23

## 0.3.42 - 2026-12-01

- docs: add OSC batch-run kit for miR-Target predictions
- fix(docker): fail the build when reference data is not world-readable
- update .gitignore

## 0.3.41 - 2026-12-01

- feat(api): estimate a job's runtime before submission
- feat(targets): accept lncRNA gene symbols in miR-LncRNA targets

## 0.3.40 - 2026-11-29

- chore(demo): ship the demo-job submitter in the image
- chore(demo): network demo pairs that bridge

## 0.3.39 - 2026-11-29

- fix(targetscan): resolve twinless TargetScan transcripts through their gene
- fix(demo): pin precursors in the demo job payloads
- chore(demo): script that submits the three demo jobs and prints the follow-up
- feat(jobs): demo jobs registry, listing route and read-only guards

## 0.3.38 - 2026-11-28

- feat(results): carry Ensembl ids and lncRNA gene labels in result rows

## 0.3.37 - 2026-11-28

- feat(targets): resolve gene targets given as Ensembl ids
- feat(mapping): add ensembl_lookup for resolving Ensembl ids to RefSeq
- feat(mapping): refresh gene_mapping from NCBI/UCSC/Ensembl; fix fly TargetScan ids
- build: track reference_mapping.db with Git LFS

## 0.3.36 - 2026-11-22

- docs: add self-hosting guide and canonical docker-compose.yml
- fix(verification): get verdicts through a validated tool call, not structured outputs

## 0.3.35 - 2026-11-21

- fix(verification): trust the system CA bundle in python3.11, report unread papers

## 0.3.34 - 2026-11-16

- fix(variants): reject a variant that cannot be built instead of skipping it

## 0.3.33 - 2026-11-15

- feat(results): build result indexes in the worker at job completion
- chore(release): v0.3.32
- fix(release): build CHANGELOG without awk -v, refuse to run when sourced
- feat(api): per-sequence result views, compare endpoint and sequence-aware enrichment
- feat(results): keep WT and variant predictions per sequence in result.db

## 0.3.32 - 2026-11-15

- fix(release): build CHANGELOG without awk -v, refuse to run when sourced
- feat(api): per-sequence result views, compare endpoint and sequence-aware enrichment
- feat(results): keep WT and variant predictions per sequence in result.db

## 0.3.31 - 2026-11-12

- feat(enrichment): enrich the job's own genes when none are sent

## 0.3.30 - 2026-11-12

- feat(enrichment): run enrichment as a background task on its own queue

## 0.3.29 - 2026-11-09

- chore(release): v0.3.28
- chore(release): v0.3.28
- fix(mirna): slice the shifted mature sequence 1-based
- chore(release): v0.3.27
- feat(verification): add same_paper_note column to result rows
- chore(config): add .env.template for NCBI and gateway credentials
- feat(verification): literature verification of mir-network triplets via PubMed and a model review

## 0.3.29 - 2026-11-08

- fix(mirna): slice the shifted mature sequence 1-based
## 0.3.28 - 2026-10-26

- chore(release): v0.3.27
- feat(verification): add same_paper_note column to result rows
- chore(config): add .env.template for NCBI and gateway credentials
- feat(verification): literature verification of mir-network triplets via PubMed and a model review

## 0.3.27 - 2026-10-26

- chore(config): add .env.template for NCBI and gateway credentials
- feat(verification): literature verification of mir-network triplets via PubMed and a model review

## 0.3.26 - 2026-10-14

- feat(network): compute a ceRNA pair score from supplied correlations

## 0.3.25 - 2026-10-06

- docs: record TargetScan support for worm
- feat(targetscan): run and map worm (cel)
- build(targetscan): add worm to the species dataset builder

## 0.3.24 - 2026-08-31

- (no changes recorded since v0.3.23)

## 0.3.23 - 2026-08-31

- docs: record TargetScan's per-genome datasets and its silent-failure mode
- feat(api): reject TargetScan on unsupported genomes, parse results per genome
- feat(targetscan): run per genome instead of always human
- build(targetscan): add species dataset builder for mouse, fly and zebrafish
- feat(targetscan): map mouse, fly and zebrafish IDs to RefSeq; gate the rest
- docs(agent-guide): bring CLAUDE.md/AGENTS.md up to the current stack
- docs(readme): refresh for miRmap 2, the three workflows, and job layout
- fix(targetscan): map ENST to RefSeq directly instead of joining on gene symbol
- chore(docker): drop the superseded three-image split Dockerfiles
- fix(rnahybrid): stop dropping every isomiR hit on the field-count guard
- fix(merge): tolerate a zero-byte part file when merging tool output
- feat(mirmap): re-apply the dG binding <= -20 target gate
- chore(release): v0.3.22
- fix(pita): give each PITA run a private cwd to stop cross-worker corruption

## 0.3.22 - 2026-08-10

- fix(pita): give each PITA run a private cwd to stop cross-worker corruption

## 0.3.21 - 2026-08-04

- (no changes recorded since v0.3.20)

## 0.3.20 - 2026-08-04

- feat(download): include enrichment results in the job result zip

## 0.3.19 - 2026-08-03

- chore: commit stray trailing newlines in README
- fix(release): don't block a release on untracked files
- fix(mirmap): restore v1 parity — drop dG gate, fix seed lengths and multi-site parsing
- fix(predict): restore v1 parity for miRanda and PITA
- chore(release): v0.3.18
- feat(network): optionally restrict prediction to the ceRNA pair targets
- fix(result): read the requested pool for network jobs instead of 500ing
- fix(progress): accumulate per-tool elapsed instead of a start/finish bracket
- chore(release): v0.3.17
- feat(network): require a numeric score on each ceRNA (gene, lncRNA) pair
- chore(release): v0.3.16
- chore(release): v0.3.15
- fix(targetscan): sanitize filenames so variant miRNAs don't crash the tool
- feat(mir-network): support multiple sequence variants per miRNA
- feat(mir-network): support per-miRNA shift/modification variants as graph nodes
- chore(release): v0.3.14
- chore(release): v0.3.13
- feat(mir-lncrna): filter predictions by user-provided lncRNA targets
- test(targets): assert Ensembl IDs are rejected on the gene path
- feat(targets): add lncRNA/gene target validation endpoint
- chore(release): v0.3.12
- fix(network): serve merged per-pool progress for mir-network jobs
- chore(release): v0.3.11
- feat(mir-network): support per-miRNA precursor selection via pre_ids
- chore(release): v0.3.10
- fix the error that -s parsed incorrectly for mirna_processing.py
- chore(release): v0.3.9
- chore(release): v0.3.8
- chore(release): v0.3.7
- feat(mirna): support custom user-supplied miRNA sequences
- chore(mirmap): remove miRmap 1.x from the image
- fix(mirmap): stop PYTHONPATH=/opt/miRmap/src shadowing miRmap 2
- feat(mirmap): migrate miRmap to miRmap 2 on python3.11
- chore(release): v0.3.6
- feat(network): add mir-network workflow for gene↔miRNA↔lncRNA visualization
- fix header-row fix for PITA
- chore(release): v0.3.5
- fix(lncrna): make miRmap resilient to oversized transcripts and partial failures
- chore(release): v0.3.4
- feat(lncrna): support PITA in the miR-LncRNA workflow
- chore(release): v0.3.3
- feat(download): include job.json and mirna.fa in result.zip
- chore(release): v0.3.2
- fix(lncrna): extract non-human Ensembl/FlyBase/WormBase transcript IDs
- chore(release): v0.3.1
- feat(lncrna): add miR-LncRNA target prediction pipeline
- chore(release): v0.3.0
- chore: harden Dockerfile for species-aware metadata + gitignore local opt mirrors
- make mirna_processing.py support other species
- add mirna meta json files for other species
- Replace non-ASCII arrow in logger.py docstring with ASCII ->
- Make RNAhybrid distribution set and KEGG library species-aware
- introduce versioning (VERSION file, release script, /api/v1/version)
- fix enrichment 500: self-contained logging, drop broken logger import
- fix per-tool progress refresh and 4+-tool overlap views
- fix prediction parsers (miRanda/miRmap) and include targets.txt in result zip
- Integrate DMISO perfect-seed-match filter into parse_result
- fix docker logs error
- minor changes
- fix an encoding bug and add pre-commit hooks
- minor changes
- increase timeout to avoid enrichment fail
- add per-job and global core limits
- add target-based filtering and parallel TargetScan support
- fix the Targetscan result file name error
- control concurrency job number
- support target file
- implement enrichment feature
- update endpoint GET /api/v1/jobs/<job_id>/result
- enable enrichment_analysis to specify output directory
- enable enrichment_analysis to support to customize organism, cutoff and gene list
- add README.md
- support to map gene id to gene label when getting result
- move reference_mapping.db to app_v1 folder
- add reference mapping files
- add more species reference files
- fix a keyerror bug
- fix a bug
- add endpoint /api/v1/<job_id>/result
- add logging and remove sanitizing in mirna_predicting.py
- make parses_result to support Ensembl transcript ID (like: ENST00000284637.14) and RefSeq mRNA ID (like: NM_001164664)
- add scripts
- support output progress
- update endpoints
- add missed script file
- fix the issue that app_v1 server is not run
- add AGENTS.md and CLAUDE.md
- minor bugs fix
- add flask app v1
- make single Dockerfile work
- add tools but not include 3utr in TargetScan and CLAPACK due to size
- update Dockerfile to integrate 6 tools into single image
- update core Dockerfile and dmiso Dockerfile
- divide tools to three separate docker images
- divide dmiso and mirmap to separate Docker file
- add h5py==2.10.0 for dmiso
- fix path issue
- add v2 python files
- integrate DMISO
- add Dockerfile
- Initial commit

## 0.3.18 - 2026-07-16

- feat(network): optionally restrict prediction to the ceRNA pair targets
- fix(result): read the requested pool for network jobs instead of 500ing
- fix(progress): accumulate per-tool elapsed instead of a start/finish bracket

## 0.3.17 - 2026-07-15

- feat(network): require a numeric score on each ceRNA (gene, lncRNA) pair

## 0.3.16 - 2026-07-06

- (no changes recorded since v0.3.15)

## 0.3.15 - 2026-07-06

- fix(targetscan): sanitize filenames so variant miRNAs don't crash the tool
- feat(mir-network): support multiple sequence variants per miRNA
- feat(mir-network): support per-miRNA shift/modification variants as graph nodes

## 0.3.14 - 2026-07-04

- (no changes recorded since v0.3.13)

## 0.3.13 - 2026-07-04

- feat(mir-lncrna): filter predictions by user-provided lncRNA targets
- test(targets): assert Ensembl IDs are rejected on the gene path
- feat(targets): add lncRNA/gene target validation endpoint

## 0.3.12 - 2026-06-29

- fix(network): serve merged per-pool progress for mir-network jobs

## 0.3.11 - 2026-06-29

- feat(mir-network): support per-miRNA precursor selection via pre_ids

## 0.3.10 - 2026-06-26

- fix the error that -s parsed incorrectly for mirna_processing.py

## 0.3.9 - 2026-06-25

- (no changes recorded since v0.3.8)

## 0.3.8 - 2026-06-25

- (no changes recorded since v0.3.7)

## 0.3.7 - 2026-06-25

- feat(mirna): support custom user-supplied miRNA sequences
- chore(mirmap): remove miRmap 1.x from the image
- fix(mirmap): stop PYTHONPATH=/opt/miRmap/src shadowing miRmap 2
- feat(mirmap): migrate miRmap to miRmap 2 on python3.11

## 0.3.6 - 2026-06-23

- feat(network): add mir-network workflow for gene↔miRNA↔lncRNA visualization
- fix header-row fix for PITA

## 0.3.5 - 2026-06-22

- fix(lncrna): make miRmap resilient to oversized transcripts and partial failures

## 0.3.4 - 2026-06-22

- feat(lncrna): support PITA in the miR-LncRNA workflow

## 0.3.3 - 2026-06-16

- feat(download): include job.json and mirna.fa in result.zip

## 0.3.2 - 2026-06-16

- fix(lncrna): extract non-human Ensembl/FlyBase/WormBase transcript IDs

## 0.3.1 - 2026-06-16

- feat(lncrna): add miR-LncRNA target prediction pipeline

## 0.3.0 - 2026-06-09

- chore: harden Dockerfile for species-aware metadata + gitignore local opt mirrors
- make mirna_processing.py support other species
- add mirna meta json files for other species
- Replace non-ASCII arrow in logger.py docstring with ASCII ->
- Make RNAhybrid distribution set and KEGG library species-aware

## 0.2.27 - 2026-05-25

Baseline release — versioning introduced (`VERSION` file, git tags, this
changelog, `/api/v1/version` endpoint, version-stamped image). Notable changes
folded into this baseline:

- **Enrichment:** fix HTTP 500 caused by a broken `from logger import get_logger`
  (the module is not on the subprocess import path); use self-contained logging.
- **Result overlap:** `_venn_stats` now emits exclusive `combinations` and
  per-degree `degrees`, enabling the 4+-tool UpSet plot and consensus histogram.
- **Per-tool progress:** `_write_progress` merges with the existing
  `progress.json` so the second prediction phase no longer overwrites the first
  (all tools persist after a page refresh).
- **Prediction parsers:** fix miRanda parsing (handle `-quiet` summary lines)
  and miRmap header extraction (use the full RefSeq/Ensembl accession).
- **Result download:** include `targets.txt` in the result `.zip`.
- **Concurrency:** per-job and global core limits (`app_v1/limits.py`).
- **Tooling:** source-encoding pre-commit guard; regression tests.
