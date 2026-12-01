import csv
import glob
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
import uuid
import zipfile

from flask import Flask, jsonify, request, send_file
from flask_cors import CORS

from app_v1.celery_app import celery_app
from app_v1.limits import MAX_CORES_PER_JOB, validate_cores
from app_v1.logger import get_logger
from app_v1.version import get_version
from app_v1.result_db import (
    COMPARE_STATUSES, compare_genes, ensure_db, gene_labels, list_sequences, query_genes,
    reference_mapping_version,
)
from app_v1.lncrna_results import ensure_lncrna_db
from app_v1.demo_jobs import demo_jobs as _demo_jobs, is_demo_job
from app_v1 import runtime_estimate
from app_v1.result_indexes import build_result_indexes
from app_v1.network_results import (
    build_network,
    load_pairs,
    DEFAULT_TOP_GENES,
    DEFAULT_TOP_LNCRNA,
)
from app_v1.parse_result import (
    TARGETSCAN_GENOMES,
    targetscan_supported as _targetscan_supported,
)
from app_v1.target_resolver import (
    genome_to_species as _genome_to_species,
    resolve_targets as _resolve_targets,
    validate_gene_targets as _validate_gene_targets,
)
from app_v1.lncrna_reference import validate_lncrna_targets as _validate_lncrna_targets
from app_v1 import enrichment_status as enrichment_state
from app_v1.variant_check import requested_variants, variant_warnings
from app_v1.targetscan_check import targetscan_warnings
from app_v1.verification import pipeline as verification
from app_v1.verification.pubmed import TISSUE as VERIFICATION_TISSUES, resolve_tissue

logger = get_logger()

BASE_DIR = os.environ.get("ISOTAR_JOB_DIR", "/opt/out/jobs")
os.makedirs(BASE_DIR, exist_ok=True)

# Frontend "workflow" -> mirna_predicting.py "--target-type" (target sequence pool).
_WORKFLOW_TARGET_TYPE = {
    "mir-target": "gene",
    "mir-lncrna": "lncrna",
}
# Tools that cannot run against a lncRNA target pool: TargetScan ignores the
# target FASTA and reads its own precomputed 3' UTR datasets. (PITA is fine -- it
# scores whatever FASTA is passed to -utr.) Mirrors LNCRNA_INCOMPATIBLE_TOOLS in
# v2/mirna_predicting.py.
LNCRNA_INCOMPATIBLE_TOOLS = {"Targetscan"}


# ceRNA pair correlations supplied by the caller: miRNA<->gene, miRNA<->lncRNA
# and gene<->lncRNA, each 0..1. All three are optional -- an omitted one is
# recorded in corr_defaulted and falls back to 1.0 at scoring time, so a pair
# with no correlation data scores on prediction consensus alone.
CORR_KEYS = ("mirna_gene", "mirna_lncrna", "gene_lncrna")


def _parse_pair_corr(raw):
    """Validate one pair's `corr` object -> (corr, defaulted_keys, error).

    Correlations are magnitudes: callers send abs(r), because the score
    multiplies the three together and a sign convention (miRNA anti-correlates
    with both partners, which co-vary) would otherwise flip the product's sign
    on an even number of negatives. Out-of-range values are rejected rather
    than clamped -- a correlation above 1 is a data error, and clamping would
    let a broken row outrank a sound one.
    """
    if raw is None:
        raw = {}
    if not isinstance(raw, dict):
        return None, None, "pair corr must be an object with keys {}".format(list(CORR_KEYS))
    corr = {}
    defaulted = []
    for key in CORR_KEYS:
        value = raw.get(key)
        if value is None:
            defaulted.append(key)
            continue
        # bool is an int subclass -- reject it so True can't pass as 1.0.
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return None, None, "pair corr.{} must be a number".format(key)
        value = float(value)
        if not math.isfinite(value):
            return None, None, "pair corr.{} must be a finite number".format(key)
        if value < 0 or value > 1:
            return None, None, "pair corr.{} must be between 0 and 1".format(key)
        corr[key] = value
    return corr, defaulted, None


def _network_tool_totals(tools):
    """Tools actually run on each pool -- the ceRNA score's denominators.

    The gene pool runs every selected tool; the lncRNA pool drops TargetScan.
    Derived from the job's own tool list rather than hardcoded 6/5 so a job on
    a species with no TargetScan release (which must drop it to be accepted at
    all) is scored out of 5 on the gene side, not penalised against a 6 it
    could never have reached.
    """
    return {
        "gene": len(tools),
        "lncrna": len([t for t in tools if t not in LNCRNA_INCOMPATIBLE_TOOLS]),
    }


def _reject_targetscan_genome(tools, genome):
    """400 body when TargetScan was asked for on a genome it cannot serve.

    TargetScan reads its own precomputed alignments, not the target FASTA, so it
    only runs where TargetScan publishes a dataset whose identifiers we can map
    back to RefSeq (TARGETSCAN_GENOMES). Reject at request time rather than let
    the run drop the tool: with no dataset the run would report fewer tools than
    were asked for, and the caller would have no way to tell that from a tool
    that ran and found nothing.

    Rat, dog, macaque, chimpanzee and opossum have no TargetScan release at
    all."""
    if "Targetscan" not in tools or _targetscan_supported(genome):
        return None
    return {
        "error": "Targetscan is not available for genome {}".format(genome),
        "hint": "TargetScan runs only on genomes it publishes datasets for: {}".format(
            ", ".join(sorted(TARGETSCAN_GENOMES))),
        "supported_genomes": sorted(TARGETSCAN_GENOMES),
    }

# The Network workflow runs BOTH target pools (gene + lncRNA) over a list of
# miRNAs in a single job, then joins gene-target <-> miRNA <-> lncRNA-target into
# a tripartite graph. It is handled separately from _WORKFLOW_TARGET_TYPE because
# it is not a single-pool run.
NETWORK_WORKFLOW = "mir-network"
# Compute scales as (miRNAs x full reference x 2 pools); cap the list so a single
# job can't fan out into an unbounded run.
MAX_NETWORK_MIRNAS = int(os.environ.get("ISOTAR_MAX_NETWORK_MIRNAS", "20"))


def _env_bool(name, default=False):
    value = os.environ.get(name)
    if value is None:
        return default
    return value.strip().lower() in ("1", "true", "yes", "on")


# A network job scans the whole reference for both pools and only applies the
# ceRNA pairs when the graph is built, so a pairs run computes the entire
# genome and keeps a sliver of it: on job 9b4b222b that was 17 of 90,515 3'UTRs
# and 4 of 195,159 lncRNAs -- over 99.98% of a 7h15m run discarded. Restricting
# each pool to its pair targets up front produced identical predictions for
# every pair target in ~37s.
#
# Off by default because it also narrows what the run leaves behind: today a
# pairs job yields a genome-wide table (via /result and the result zip) that the
# graph itself never shows. Restricting drops that byproduct, which is a real
# choice rather than a free win -- so it is opt-in per job, with this env var
# setting the deployment default.
NETWORK_RESTRICT_TO_PAIRS_DEFAULT = _env_bool("ISOTAR_NETWORK_RESTRICT_TO_PAIRS", False)

# --- Enrichment --------------------------------------------------------------
# Enrichr takes about a minute for a few thousand genes. Run synchronously, that
# held the API's single gunicorn worker and stalled every other request, so it
# runs as a Celery task on its own queue (its own worker in
# app_supervisord.conf), never behind long prediction jobs.
ENRICHMENT_QUEUE = os.environ.get("ISOTAR_ENRICHMENT_QUEUE", "enrichment")
ENRICHMENT_TIMEOUT = int(os.environ.get("ISOTAR_ENRICHMENT_TIMEOUT", "900"))

# --- Literature verification of a network job's triplets -------------------
# Each (gene, lncRNA) pair x bridge miRNA is searched against PubMed in three
# evidence tiers per arm plus a same-paper query (app_v1/verification/). Only
# human is supported: the tissue/cancer terms and the lncRNA symbol table are
# human. The optional model review of the hits runs under python3.11 through an
# Anthropic-compatible gateway (ANTHROPIC_BASE_URL + ANTHROPIC_AUTH_TOKEN) and
# is offered only when that gateway is configured.
VERIFICATION_GENOMES = tuple(
    g.strip() for g in os.environ.get("ISOTAR_VERIFICATION_GENOMES", "hg19,hg38").split(",") if g.strip())
# Dedicated Celery queue: one worker with concurrency 1 is what keeps the whole
# deployment under NCBI's 10 requests/second, however many users click.
VERIFICATION_QUEUE = os.environ.get("ISOTAR_VERIFICATION_QUEUE", "verification")
# Shared caches live beside the jobs directory, not inside a job, so every job
# benefits from every earlier search and every paper already read.
VERIFICATION_SHARED_DIR = os.environ.get(
    "ISOTAR_VERIFICATION_DIR", os.path.join(os.path.dirname(BASE_DIR.rstrip("/")), "verification"))


def _verification_llm_available():
    return bool(os.environ.get("ANTHROPIC_AUTH_TOKEN") or os.environ.get("ANTHROPIC_API_KEY"))


def _verification_config():
    return {
        "api_key": os.environ.get("NCBI_API_KEY", ""),
        "email": os.environ.get("NCBI_EMAIL", ""),
        "cache_path": os.environ.get("ISOTAR_PUBMED_CACHE",
                                     os.path.join(VERIFICATION_SHARED_DIR, "pubmed_cache.db")),
        "cache_max_age_days": int(os.environ.get("ISOTAR_PUBMED_CACHE_DAYS", "0")),
        "retmax": int(os.environ.get("ISOTAR_PUBMED_RETMAX", "20")),
        "max_triplets": int(os.environ.get("ISOTAR_VERIFICATION_MAX_TRIPLETS", "500")),
        "python": os.environ.get("ISOTAR_VERIFICATION_PYTHON", "python3.11"),
        "model": os.environ.get("ISOTAR_VERIFICATION_MODEL", "claude-opus-5-5"),
        "max_papers": int(os.environ.get("ISOTAR_VERIFICATION_MAX_PAPERS", "40")),
        "verdict_cache": os.environ.get("ISOTAR_VERDICT_CACHE",
                                        os.path.join(VERIFICATION_SHARED_DIR, "verdicts.db")),
        "llm_timeout": int(os.environ.get("ISOTAR_VERIFICATION_TIMEOUT", "3600")),
    }


app = Flask(__name__)

_cors_origins = os.environ.get("ISOTAR_CORS_ORIGINS", "*")
if _cors_origins != "*":
    _cors_origins = [o.strip() for o in _cors_origins.split(",") if o.strip()]
CORS(app, resources={r"/api/*": {"origins": _cors_origins}})

_VERSION = get_version()


@app.route("/api/v1/version", methods=["GET"])
def version():
    """Report the running backend version (matches the Docker image / git tag)."""
    return jsonify({"name": "isotar-v2-backend", "version": _VERSION})


def _job_path(job_id):
    return os.path.join(BASE_DIR, job_id)


def _job_meta_path(job_id):
    return os.path.join(_job_path(job_id), "job.json")


def _progress_path(job_id):
    return os.path.join(_job_path(job_id), "output", "progress.json")


# mir-network runs every tool against two target pools (gene + lncRNA), each in
# its own output subdirectory, so each pool writes its OWN progress.json. There
# is no top-level output/progress.json for a network job -- without merging
# these the API would serve no progress and the UI would show every tool stuck
# "pending". These are the pool subdirectories run_job() passes as `-o`.
_NETWORK_POOLS = ("gene", "lncrna")


def _combine_tool_status(entries):
    """Combine one tool's status across the pools it ran in. A tool is only
    'done' when every pool finished it; 'running' if any pool is running it;
    'pending' otherwise.

    started_at/finished_at bracket the pools (earliest start, latest finish) and
    are shown as-is, but they are NOT a duration: a tool's bracket also contains
    every other tool's work, so reading elapsed off it reported 3h58m for a
    miRanda that ran for 71 seconds, and the column summed to 21h on a 7h job.
    Duration comes from `elapsed`, which the runner accumulates per run; here it
    sums across pools. Left None for pre-`elapsed` jobs so the UI can tell
    "unknown" apart from zero."""
    statuses = [e.get("status") for e in entries]
    if "running" in statuses:
        status = "running"
    elif statuses and all(s == "done" for s in statuses):
        status = "done"
    elif "failed" in statuses:
        status = "failed"
    else:
        status = "pending"

    starts = [e.get("started_at") for e in entries if e.get("started_at") is not None]
    started_at = min(starts) if starts else None
    if status == "done":
        finishes = [e.get("finished_at") for e in entries if e.get("finished_at") is not None]
        finished_at = max(finishes) if finishes else None
    else:
        finished_at = None

    elapsed_values = [e.get("elapsed") for e in entries if e.get("elapsed") is not None]
    elapsed = sum(elapsed_values) if elapsed_values else None
    # Earliest in-flight run, so the UI can live-count elapsed + (now - since)
    # while a tool is still working in one or both pools.
    since = [e.get("running_since") for e in entries if e.get("running_since") is not None]
    running_since = min(since) if since else None

    return {"status": status, "started_at": started_at, "finished_at": finished_at,
            "elapsed": elapsed, "running_since": running_since}


def _merge_pool_progress(pool_files):
    """Merge per-pool progress.json files into a single per-tool view keyed by
    bare tool name (what the frontend matches against job['tools']). Returns None
    when no pool file is readable."""
    by_tool = {}
    order = []
    updated_at = 0
    for path in pool_files:
        try:
            with open(path, "r") as f:
                data = json.load(f)
        except (ValueError, IOError):
            continue
        updated_at = max(updated_at, data.get("updated_at") or 0)
        for tool, info in (data.get("tools_status") or {}).items():
            if tool not in by_tool:
                by_tool[tool] = []
                order.append(tool)
            by_tool[tool].append(info)

    if not by_tool:
        return None

    tools_status = {tool: _combine_tool_status(by_tool[tool]) for tool in order}
    completed = sum(1 for t in tools_status if tools_status[t]["status"] == "done")
    current = next((t for t in order if tools_status[t]["status"] == "running"), None)
    return {
        "total_tools": len(tools_status),
        "completed_tools": completed,
        "current_tool": current,
        "tools_status": tools_status,
        "updated_at": updated_at,
    }


def _write_meta(job_id, data):
    with open(_job_meta_path(job_id), "w") as f:
        json.dump(data, f, indent=2)


def _load_meta(job_id):
    with open(_job_meta_path(job_id), "r") as f:
        return json.load(f)


def _load_progress(job_id):
    path = _progress_path(job_id)
    if os.path.exists(path):
        try:
            with open(path, "r") as f:
                return json.load(f)
        except (ValueError, IOError):
            return None

    # No top-level progress.json -- a network job writes one per pool instead.
    output_dir = os.path.join(_job_path(job_id), "output")
    pool_files = [
        os.path.join(output_dir, pool, "progress.json")
        for pool in _NETWORK_POOLS
    ]
    pool_files = [p for p in pool_files if os.path.exists(p)]
    if pool_files:
        return _merge_pool_progress(pool_files)
    return None


def _finalize_progress(job_id):
    """Reconcile every progress.json once all prediction groups have returned.

    The run is over, so no tool can still be legitimately 'running' (and none
    'pending'): a tool left in either state had its runner die mid-tool -- the
    subprocess exits non-zero and never writes a terminal status, yet the job
    still succeeds on whatever other tools/pools produced output. Without this
    the UI shows a finished job with a tool stuck on 'Running'. Flip any
    non-'done' tool to 'failed' and clear current_tool. Rewrites the top-level
    progress.json (mir-target/mir-lncrna) and each per-pool file (mir-network)."""
    output_dir = os.path.join(_job_path(job_id), "output")
    paths = [os.path.join(output_dir, "progress.json")]
    paths += [os.path.join(output_dir, pool, "progress.json")
              for pool in _NETWORK_POOLS]
    now = int(time.time())
    for path in paths:
        if not os.path.exists(path):
            continue
        try:
            with open(path, "r") as f:
                data = json.load(f)
        except (ValueError, IOError):
            continue
        tools_status = data.get("tools_status") or {}
        changed = False
        for info in tools_status.values():
            if info.get("status") != "done":
                info["status"] = "failed"
                if info.get("finished_at") is None:
                    info["finished_at"] = now
                # Bank the dead run's time and close it out. running_since must
                # be cleared or the UI live-counts a tool that is never coming
                # back, and the partial run would otherwise vanish from elapsed.
                started = info.get("running_since")
                if started is not None:
                    info["elapsed"] = (info.get("elapsed") or 0) + max(0, now - started)
                    info["running_since"] = None
                changed = True
        if not changed:
            continue
        data["current_tool"] = None
        data["completed_tools"] = sum(
            1 for v in tools_status.values() if v.get("status") == "done")
        data["updated_at"] = now
        try:
            with open(path, "w") as f:
                json.dump(data, f)
        except IOError:
            pass


# Custom miRNA sequence bounds -- mirror v2/mirna_processing.py
# (MIN_LENGTH / MAX_LENGTH / VALID_NUCLEOTIDES).
_MIRNA_SEQ_MIN_LEN = 17
_MIRNA_SEQ_MAX_LEN = 30
_MIRNA_SEQ_ALPHABET = set("ACGTU")


def _validate_mirna_seq(seq):
    """Validate a user-supplied custom miRNA sequence.

    Returns (normalized_seq, error) where error is (message, status) or None.
    Mirrors mirna_processing.py: 17-30 nt, alphabet A C G T U (case-insensitive).
    """
    if not isinstance(seq, str):
        return None, ("mirna_seq must be a string", 400)
    s = seq.strip().upper()
    if not s:
        return None, ("mirna_seq must not be empty", 400)
    invalid = sorted(set(s) - _MIRNA_SEQ_ALPHABET)
    if invalid:
        return None, ("mirna_seq contains invalid nucleotides {} (allowed: A C G T U)".format(invalid), 400)
    if not (_MIRNA_SEQ_MIN_LEN <= len(s) <= _MIRNA_SEQ_MAX_LEN):
        return None, ("mirna_seq length {} is outside the allowed range ({}-{})".format(
            len(s), _MIRNA_SEQ_MIN_LEN, _MIRNA_SEQ_MAX_LEN), 400)
    return s, None


def _append_processing_args(cmd, modifications, shift, pre_id):
    """Append the miRBase-relative operation flags shared by the single-miRNA and
    network processing paths, so the two cannot drift.

    modifications: list of modification strings (or None); shift: 'left|right'
    string (or None); pre_id: precursor id for multi-precursor miRNAs (or None)."""
    for mod in modifications or []:
        cmd.extend(["-m", mod])
    if modifications or shift:
        # A requested variant that cannot be built (a modification whose base
        # does not match, a variant outside 17-30 nt) is an error, not a
        # warning: skipped, the job ran the wild type alone and still reported
        # success.
        cmd.append("--strict")
    if shift:
        # Use the --shift=VALUE form (not ["-s", shift]): a negative left-shift
        # like "-7|1" starts with "-" and isn't a valid negative number (the
        # "|1" breaks argparse's negative-number matcher), so space-separated
        # argparse treats it as an unknown option and dies with "expected one
        # argument" (exit 2). The =-joined form binds the value and parses cleanly.
        cmd.append("--shift=" + shift)
    if modifications and shift:
        cmd.append("-b")
    if pre_id:
        cmd.extend(["--pre-id", pre_id])
    return cmd


def _normalize_mirna_variants(mirna_ids, shifts, modifications, variants):
    """Fold the single shifts/modifications maps and the multi `variants` map into
    one {mirna_id: [ {shift, modifications}, ... ]} structure.

    Each spec is a sequence operation that mirna_processing.py turns into one
    variant record (WT is emitted alongside regardless). The single shifts/
    modifications maps contribute at most one implicit spec per miRNA; `variants`
    contributes an explicit list. A miRNA with no operation is absent from the
    result (processed WT-only). Identical specs are de-duplicated."""
    out = {}
    for mid in mirna_ids:
        specs = []
        s, m = shifts.get(mid), modifications.get(mid)
        if s or m:
            specs.append({"shift": s or None, "modifications": list(m or [])})
        for spec in variants.get(mid, []):
            norm = {"shift": spec.get("shift") or None,
                    "modifications": list(spec.get("modifications") or [])}
            if norm not in specs:
                specs.append(norm)
        if specs:
            out[mid] = specs
    return out


def _concat_fasta_dedup(part_paths, out_path):
    """Concatenate FASTA parts into out_path, keeping the first record per header.

    Each variant run of a miRNA emits an identical ',WT' record, so dedup by
    header yields a single WT plus one record per distinct variant. Streams line
    by line (records are header + sequence lines) like filter_utr_fasta."""
    seen = set()
    with open(out_path, "w") as out:
        for part in part_paths:
            with open(part, "r") as pf:
                write = False
                for line in pf:
                    if line.startswith(">"):
                        header = line.rstrip("\n")
                        write = header not in seen
                        if write:
                            seen.add(header)
                    if write:
                        out.write(line if line.endswith("\n") else line + "\n")
    return out_path


class MirnaProcessingError(RuntimeError):
    """mirna_processing.py failed; the message is the script's own reason."""


def _run_mirna_processing(cmd, timeout=120):
    """Run mirna_processing.py. Raises MirnaProcessingError carrying the
    script's "Error: ..." line, so a failure reads e.g. "Modification '4:C|U'
    cannot be applied to UACAGUACUGUGAUAACUGAA: Expected 'C' at position 4,
    found 'A'" rather than a bare non-zero exit status. stdin is closed so a
    multi-precursor prompt fails instead of hanging."""
    with open(os.devnull, "rb") as devnull:
        proc = subprocess.run(cmd, stdin=devnull, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, universal_newlines=True,
                              timeout=timeout)
    if proc.returncode != 0:
        lines = [l.strip() for l in (proc.stderr or proc.stdout or "").splitlines() if l.strip()]
        reason = lines[-1] if lines else "exit status {}".format(proc.returncode)
        if reason.startswith("Error: "):
            reason = reason[len("Error: "):]
        raise MirnaProcessingError(reason)
    return proc


def _check_mirna_operations(mirna_id, modifications, shift, pre_id):
    """Dry-run mirna_processing.py for a requested variant at submit time.

    Returns None when the variant can be built, else the script's reason.
    Reuses the script itself rather than a second validator, so the check
    cannot drift from what the job will run."""
    if not (modifications or shift):
        return None
    with tempfile.TemporaryDirectory() as tmp:
        cmd = ["python2.7", "/opt/v2/mirna_processing.py", mirna_id,
               "-o", os.path.join(tmp, "check.fa")]
        _append_processing_args(cmd, modifications, shift, pre_id)
        try:
            _run_mirna_processing(cmd, timeout=60)
        except MirnaProcessingError as e:
            return str(e)
        except subprocess.TimeoutExpired:
            return "checking the requested variant timed out"
    return None


def _process_single_mirna(job_id, mirna_id, fasta_path, modifications, shift, pre_id,
                          mirna_seq=None):
    """Generate mirna.fa for one miRNA: a user-supplied custom sequence when
    mirna_seq is given, otherwise the miRBase WT (+ optional modifications/shift)."""
    cmd = [
        "python2.7",
        "/opt/v2/mirna_processing.py",
        mirna_id,
        "-o",
        fasta_path,
    ]
    if mirna_seq:
        # Custom miRNA: pass the raw sequence straight through. modifications/
        # shift/pre_id need miRBase precursor context a custom sequence lacks,
        # so they are not applied.
        cmd.extend(["--seq", mirna_seq])
    else:
        _append_processing_args(cmd, modifications, shift, pre_id)
    logger.info("step=processing job_id=%s", job_id)
    try:
        _run_mirna_processing(cmd)
    except MirnaProcessingError as e:
        raise MirnaProcessingError("miRNA processing failed: {}".format(e))


def _process_mirna_list(job_id, mirna_ids, fasta_path, meta):
    """Process each miRNA (WT plus any requested variants) into one mirna.fa.

    A miRNA with sequence operations is run once per variant spec (each emits WT
    plus that variant); the WT records dedupe on concat, so the FASTA holds a
    single WT and one record per distinct variant. Per-run failures are recorded
    in meta['mirna_errors'] and that variant is skipped; the job only aborts if
    EVERY run failed. stdin is closed so an interactive precursor prompt
    (multi-precursor miRNA without a pre-id) raises EOFError instead of hanging."""
    job_dir = _job_path(job_id)
    parts_dir = os.path.join(job_dir, "mirna_parts")
    os.makedirs(parts_dir, exist_ok=True)
    logger.info("step=processing job_id=%s mirnas=%d", job_id, len(mirna_ids))

    # Per-miRNA precursor selection + variant specs. mirna_variants is normalized
    # at submit; recompute from the raw maps if an older/hand-built meta lacks it.
    pre_ids = meta.get("pre_ids") or {}
    mirna_variants = meta.get("mirna_variants")
    if mirna_variants is None:
        mirna_variants = _normalize_mirna_variants(
            mirna_ids, meta.get("shifts") or {}, meta.get("modifications") or {},
            meta.get("variants") or {})

    mirna_errors = {}
    part_paths = []
    for idx, mirna_id in enumerate(mirna_ids):
        pre_id = pre_ids.get(mirna_id)
        # No specs -> a single WT-only run (spec is None). Otherwise one run per
        # variant, each also emitting the shared WT (deduped on concat).
        specs = mirna_variants.get(mirna_id) or [None]
        for vidx, spec in enumerate(specs):
            part = os.path.join(parts_dir, "{}_{}.fa".format(idx, vidx))
            cmd = ["python2.7", "/opt/v2/mirna_processing.py", mirna_id, "-o", part]
            if spec is None:
                _append_processing_args(cmd, None, None, pre_id)
            else:
                _append_processing_args(cmd, spec.get("modifications"),
                                        spec.get("shift"), pre_id)
            try:
                _run_mirna_processing(cmd)
                part_paths.append(part)
            except (MirnaProcessingError, subprocess.TimeoutExpired) as e:
                key = mirna_id if spec is None else "{}#{}".format(mirna_id, vidx)
                mirna_errors[key] = str(e)
                logger.error("mirna processing failed job_id=%s mirna=%s variant=%s error=%s",
                             job_id, mirna_id, vidx, e)

    if not part_paths:
        raise RuntimeError("all miRNAs failed processing: {}".format(mirna_errors))

    _concat_fasta_dedup(part_paths, fasta_path)

    if mirna_errors:
        meta["mirna_errors"] = mirna_errors


def _run_prediction_pool(job_id, fasta_path, tools, genome, target_type,
                         pool_output_dir, cores, target_file, tool_errors, label=None):
    """Run the selected tools against one target pool as two subprocess groups:
    the python3.6 tools, then miRmap under python3.11. A failure in one group is
    recorded in tool_errors (keyed '<label>:<tools>' when label is set, or the
    bare tool key otherwise) and never discards the other group's results.
    Returns the number of groups attempted."""
    os.makedirs(pool_output_dir, exist_ok=True)
    groups_run = 0

    other_tools = [t for t in tools if t != "miRmap"]
    if other_tools:
        groups_run += 1
        key = "+".join(other_tools) if label is None else "{}:{}".format(label, "+".join(other_tools))
        logger.info("running python3.6 tools=%s pool=%s job_id=%s", other_tools, label or target_type, job_id)
        cmd = [
            "python3.6",
            "/opt/v2/mirna_predicting.py",
            "-c", str(cores),
            "-i", fasta_path,
            "-t",
        ] + other_tools + ["-g", genome, "-tt", target_type, "-o", pool_output_dir]
        if target_file:
            cmd += ["-tf", target_file]
        try:
            subprocess.check_call(cmd)
        except subprocess.CalledProcessError as e:
            tool_errors[key] = str(e)
            logger.error("tool group failed job_id=%s pool=%s tools=%s error=%s",
                         job_id, label or target_type, other_tools, e)

    if "miRmap" in tools:
        groups_run += 1
        key = "miRmap" if label is None else "{}:miRmap".format(label)
        logger.info("running python3.11 tools=['miRmap'] pool=%s job_id=%s", label or target_type, job_id)
        cmd = [
            "python3.11",
            "/opt/v2/mirna_predicting.py",
            "-c", str(cores),
            "-i", fasta_path,
            "-t", "miRmap",
            "-g", genome,
            "-tt", target_type,
            "-o", pool_output_dir,
        ]
        if target_file:
            cmd += ["-tf", target_file]
        try:
            subprocess.check_call(cmd)
        except subprocess.CalledProcessError as e:
            tool_errors[key] = str(e)
            logger.error("tool group failed job_id=%s pool=%s tools=['miRmap'] error=%s",
                         job_id, label or target_type, e)

    return groups_run


@celery_app.task(bind=True)
def run_job(self, job_id):
    meta = _load_meta(job_id)
    meta["status"] = "running"
    meta["task_id"] = self.request.id
    meta["started_at"] = int(time.time())
    _write_meta(job_id, meta)

    job_dir = _job_path(job_id)
    output_dir = os.path.join(job_dir, "output")
    os.makedirs(output_dir, exist_ok=True)

    try:
        tools = meta["tools"]
        genome = meta.get("genome", "hg38")
        cores = int(meta.get("cores", 1))
        workflow = meta.get("workflow", "mir-target")
        is_network = workflow == NETWORK_WORKFLOW
        fasta_path = os.path.join(job_dir, "mirna.fa")

        # --- processing: generate mirna.fa (one miRNA, or a list for network) ---
        if is_network:
            mirna_ids = meta.get("mirna_ids", [])
            logger.info("network job started job_id=%s mirnas=%d tools=%s genome=%s cores=%s",
                        job_id, len(mirna_ids), tools, genome, cores)
            _process_mirna_list(job_id, mirna_ids, fasta_path, meta)
        else:
            mirna_id = meta["mirna_id"]
            logger.info("job started job_id=%s mirna_id=%s tools=%s genome=%s cores=%s",
                        job_id, mirna_id, tools, genome, cores)
            _process_single_mirna(
                job_id, mirna_id, fasta_path,
                meta.get("modifications", []), meta.get("shift"), meta.get("pre_id"),
                meta.get("mirna_seq"),
            )
        meta["step"] = "processing"
        _write_meta(job_id, meta)

        meta["step"] = "predicting"
        _write_meta(job_id, meta)
        logger.info("step=predicting job_id=%s", job_id)

        # The tools run as two independent subprocess groups per pool (python3.6
        # tools, then miRmap under python3.11). A failure in one group must not
        # discard the results of the others -- each runs in its own try/except
        # (in _run_prediction_pool) and failures are recorded in tool_errors. The
        # job is only marked failed if EVERY group failed (nothing to return);
        # otherwise it succeeds with whatever results were produced and the
        # failed tools noted in meta["tool_errors"].
        tool_errors = {}
        groups_run = 0

        if is_network:
            # Run BOTH target pools over the same miRNA list. TargetScan can only
            # scan the 3' UTR (gene) pool -- drop it on the lncRNA pass.
            #
            # Target filter per pool: None means scan the whole reference and let
            # the ceRNA pairs filter at result-build time (the default, and the
            # only option for a discovery run, which has no pairs to narrow to).
            # A restrict_to_pairs job instead narrows each pool to that pair
            # side's own targets up front -- same predictions for those targets,
            # a fraction of the work.
            pool_targets = meta.get("pool_target_files") or {}
            groups_run += _run_prediction_pool(
                job_id, fasta_path, tools, genome, "gene",
                os.path.join(output_dir, "gene"), cores, pool_targets.get("gene"),
                tool_errors, label="gene")
            lncrna_tools = [t for t in tools if t not in LNCRNA_INCOMPATIBLE_TOOLS]
            if lncrna_tools:
                groups_run += _run_prediction_pool(
                    job_id, fasta_path, lncrna_tools, genome, "lncrna",
                    os.path.join(output_dir, "lncrna"), cores, pool_targets.get("lncrna"),
                    tool_errors, label="lncrna")
        else:
            target_type = _WORKFLOW_TARGET_TYPE.get(workflow, "gene")
            groups_run += _run_prediction_pool(
                job_id, fasta_path, tools, genome, target_type,
                output_dir, cores, meta.get("target_file"), tool_errors, label=None)

        # Every prediction group has returned -- reconcile progress so a tool
        # whose runner died mid-run shows as failed, not eternally "running".
        _finalize_progress(job_id)

        if tool_errors and len(tool_errors) >= groups_run:
            # Every tool group failed -- there are no results to return.
            meta["status"] = "failed"
            meta["finished_at"] = int(time.time())
            meta["error"] = "All prediction tools failed: {}".format(tool_errors)
            _write_meta(job_id, meta)
            logger.error("job failed job_id=%s error=%s", job_id, tool_errors)
            return

        # Build the result databases here, in the worker, so the first /result
        # call is a cached read. Built lazily on the request instead, a large
        # job held the API's single gunicorn worker for the whole parse and
        # outlived the frontend proxy's 30 s cap. A failure is logged inside
        # build_result_indexes and never fails the job: the raw tool output is
        # intact and the route's lazy build remains the fallback.
        meta["step"] = "indexing"
        _write_meta(job_id, meta)
        logger.info("step=indexing job_id=%s", job_id)
        build_result_indexes(output_dir, workflow, logger=logger, job_id=job_id)

        meta["status"] = "succeeded"
        meta["finished_at"] = int(time.time())
        meta["result_path"] = output_dir
        if tool_errors:
            meta["tool_errors"] = tool_errors
        _write_meta(job_id, meta)
        logger.info("job succeeded job_id=%s tool_errors=%s", job_id, tool_errors)
    except subprocess.CalledProcessError as e:
        meta["status"] = "failed"
        meta["finished_at"] = int(time.time())
        meta["error"] = "Command failed: {}".format(e)
        _write_meta(job_id, meta)
        logger.error("job failed job_id=%s error=%s", job_id, e)
    except Exception as e:
        meta["status"] = "failed"
        meta["finished_at"] = int(time.time())
        meta["error"] = str(e)
        _write_meta(job_id, meta)
        logger.error("job failed job_id=%s error=%s", job_id, e)


def _write_pool_target_files(job_id, resolved_pairs):
    """Write each network pool's target list, for a restrict_to_pairs run.

    One file per pool, written as <output>/<pool>/targets.txt -- the same name
    and shape the single-pool workflows use, so it serves both purposes:
      * mirna_predicting.py -tf, which filters that pool's reference FASTA
        (filter_utr_fasta for gene, filter_lncrna_fasta for lncrna); and
      * the parse-time targets filter in result_db._build_db, which is what
        keeps TargetScan consistent -- it ignores the target FASTA and scans
        its own precomputed datasets, so -tf alone would leave it reporting
        genome-wide hits alongside four pool-restricted tools.

    Pools get different identifier types (RefSeq vs Ensembl transcript), which
    is why these are per-pool rather than one shared file.
    """
    output_dir = os.path.join(_job_path(job_id), "output")
    targets = {
        "gene": sorted({r for p in resolved_pairs for r in p.get("gene_refseqs", [])}),
        "lncrna": sorted({p["lncrna"] for p in resolved_pairs if p.get("lncrna")}),
    }
    paths = {}
    for pool, ids in targets.items():
        pool_dir = os.path.join(output_dir, pool)
        os.makedirs(pool_dir, exist_ok=True)
        path = os.path.join(pool_dir, "targets.txt")
        with open(path, "w") as f:
            for i in ids:
                f.write(i + "\n")
        paths[pool] = path
    return {"paths": paths, "counts": {k: len(v) for k, v in targets.items()}}


def _submit_network_job(data, tools):
    """Validate, resolve, and enqueue a mir-network job (list of miRNAs + both
    target pools + optional ceRNA (gene, lncRNA) pairs).

    Each pair may carry a `corr` object with up to three correlation magnitudes
    (mirna_gene, mirna_lncrna, gene_lncrna, each 0..1). They are stored with the
    job and combined with per-pool tool agreement into the ceRNA score at
    /network query time; see compute_network's SCORE_VERSION 1 formula."""
    mirna_ids = data.get("mirna_ids") or []
    pairs_in = data.get("pairs") or []

    if not tools:
        return jsonify({"error": "tools are required"}), 400
    if (not isinstance(mirna_ids, list) or not mirna_ids
            or not all(isinstance(m, str) and m.strip() for m in mirna_ids)):
        return jsonify({"error": "mirna_ids must be a non-empty list of miRNA ID strings"}), 400

    # Dedupe while preserving the user's order.
    seen = set()
    mirna_ids = [m.strip() for m in mirna_ids
                 if m.strip() not in seen and not seen.add(m.strip())]
    if len(mirna_ids) > MAX_NETWORK_MIRNAS:
        return jsonify({"error": "too many miRNAs for one network job",
                        "max": MAX_NETWORK_MIRNAS, "count": len(mirna_ids)}), 400

    # Optional per-miRNA precursor selection: {"<mirna_id>": "<pre_id>", ...}.
    # Only multi-precursor miRNAs (e.g. hsa-let-7a-5p -> let-7a-1/-2/-3) need an
    # entry; unambiguous ids resolve on their own in mirna_processing.py. Keys
    # must reference a submitted miRNA so a typo surfaces as a 400 instead of
    # being silently ignored (and the miRNA then dropped for missing a pre-id).
    pre_ids_in = data.get("pre_ids") or {}
    if not isinstance(pre_ids_in, dict):
        return jsonify({"error": "pre_ids must be an object mapping miRNA id -> precursor id"}), 400
    pre_ids = {}
    for k, v in pre_ids_in.items():
        if not (isinstance(k, str) and isinstance(v, str) and k.strip() and v.strip()):
            return jsonify({"error": "pre_ids must map non-empty miRNA id strings to non-empty precursor id strings"}), 400
        pre_ids[k.strip()] = v.strip()
    unknown_pre_ids = sorted(k for k in pre_ids if k not in mirna_ids)
    if unknown_pre_ids:
        return jsonify({"error": "pre_ids references miRNAs not in mirna_ids",
                        "unknown": unknown_pre_ids}), 400

    # Optional per-miRNA sequence operations, applied on top of the miRBase WT:
    #   shifts:        {"<mirna_id>": "left|right"}  (e.g. "-7|1")
    #   modifications: {"<mirna_id>": ["<mod>", ...]}
    # mirna_processing.py emits the WT plus a record per variant; the network
    # keeps each variant as its own node (see _mirna_node_id). Keys must be a
    # submitted miRNA so a typo 400s instead of being silently ignored.
    shifts_in = data.get("shifts") or {}
    mods_in = data.get("modifications") or {}
    if not isinstance(shifts_in, dict) or not isinstance(mods_in, dict):
        return jsonify({"error": "shifts and modifications must be objects keyed by miRNA id"}), 400
    shifts = {}
    for k, v in shifts_in.items():
        if not (isinstance(k, str) and isinstance(v, str) and k.strip() and v.strip()):
            return jsonify({"error": "shifts must map a miRNA id to a non-empty 'left|right' string"}), 400
        shifts[k.strip()] = v.strip()
    modifications = {}
    for k, v in mods_in.items():
        if not (isinstance(k, str) and k.strip() and isinstance(v, list)
                and v and all(isinstance(x, str) and x.strip() for x in v)):
            return jsonify({"error": "modifications must map a miRNA id to a non-empty list of modification strings"}), 400
        modifications[k.strip()] = [x.strip() for x in v]

    # Optional multiple variants per miRNA (superset of shifts/modifications):
    #   variants: {"<mirna_id>": [{"shift": "-7|1"}, {"modifications": ["8:A|U"]}, ...]}
    # Each spec needs at least one of shift / modifications and becomes its own
    # variant node. The single maps above are folded in as one implicit spec.
    variants_in = data.get("variants") or {}
    if not isinstance(variants_in, dict):
        return jsonify({"error": "variants must be an object keyed by miRNA id"}), 400
    variants = {}
    for k, specs in variants_in.items():
        if not (isinstance(k, str) and k.strip() and isinstance(specs, list) and specs):
            return jsonify({"error": "variants must map a miRNA id to a non-empty list of variant specs"}), 400
        parsed = []
        for spec in specs:
            if not isinstance(spec, dict):
                return jsonify({"error": "each variant spec must be an object with shift and/or modifications"}), 400
            vshift = spec.get("shift")
            vmods = spec.get("modifications")
            if vshift is not None and not (isinstance(vshift, str) and vshift.strip()):
                return jsonify({"error": "variant shift must be a non-empty 'left|right' string"}), 400
            if vmods is not None and not (isinstance(vmods, list) and vmods
                                          and all(isinstance(x, str) and x.strip() for x in vmods)):
                return jsonify({"error": "variant modifications must be a non-empty list of modification strings"}), 400
            vshift = vshift.strip() if vshift else None
            vmods = [x.strip() for x in vmods] if vmods else []
            if not vshift and not vmods:
                return jsonify({"error": "each variant spec needs a shift and/or modifications"}), 400
            parsed.append({"shift": vshift, "modifications": vmods})
        variants[k.strip()] = parsed

    unknown_ops = sorted((set(shifts) | set(modifications) | set(variants)) - set(mirna_ids))
    if unknown_ops:
        return jsonify({"error": "shifts/modifications/variants reference miRNAs not in mirna_ids",
                        "unknown": unknown_ops}), 400

    mirna_variants = _normalize_mirna_variants(mirna_ids, shifts, modifications, variants)
    for mid, specs in mirna_variants.items():
        for spec in specs:
            op_err = _check_mirna_operations(mid, spec.get("modifications"),
                                             spec.get("shift"), pre_ids.get(mid))
            if op_err:
                logger.warning("network job rejected: variant cannot be built mirna_id=%s spec=%s error=%s",
                               mid, spec, op_err)
                return jsonify({
                    "error": "a requested variant of {} cannot be built: {}".format(mid, op_err),
                    "variant": spec,
                    "hint": "modification positions count from the first base of the mature "
                            "sequence (after any shift); the original base must match",
                }), 400

    cores, cores_err = validate_cores(data.get("cores"))
    if cores_err:
        msg, status = cores_err
        return jsonify({"error": msg, "max_cores_per_job": MAX_CORES_PER_JOB}), status

    genome = data.get("genome", "hg38")

    ts_err = _reject_targetscan_genome(tools, genome)
    if ts_err:
        logger.warning("network job rejected: targetscan unavailable genome=%s", genome)
        return jsonify(ts_err), 400

    if not isinstance(pairs_in, list):
        return jsonify({"error": "pairs must be a list of {gene, lncrna, corr} objects"}), 400

    # Resolve each pair's gene symbol/accession to RefSeq before creating job
    # state, so a 400 leaves no orphan dir. A symbol may expand to several RefSeq.
    resolved_pairs = []
    unresolved_genes = []
    for p in pairs_in:
        if not isinstance(p, dict):
            return jsonify({"error": "each pair must be an object with gene, lncrna and optional corr"}), 400
        gene = (p.get("gene") or "").strip()
        lncrna = (p.get("lncrna") or "").strip()
        if not gene or not lncrna:
            return jsonify({"error": "each pair requires a non-empty gene and lncrna"}), 400
        corr, corr_defaulted, corr_error = _parse_pair_corr(p.get("corr"))
        if corr_error:
            return jsonify({"error": corr_error, "gene": gene, "lncrna": lncrna,
                            "hint": "each correlation is optional; when given it "
                                    "must be a magnitude between 0 and 1"}), 400
        refseqs, unresolved = _resolve_targets([gene], genome)
        if unresolved:
            unresolved_genes.extend(unresolved)
            continue
        resolved_pairs.append({
            "gene": gene,
            "gene_refseqs": sorted(refseqs),
            "lncrna": lncrna,
            "corr": corr,
            "corr_defaulted": corr_defaulted,
        })
    if unresolved_genes:
        return jsonify({
            "error": "unresolved pair genes",
            "unresolved": unresolved_genes,
            "hint": "gene symbols not found in gene_mapping for species {}".format(
                _genome_to_species(genome)),
        }), 400

    # Scan only the pairs' own targets instead of the whole reference. Opt-in
    # per job; ISOTAR_NETWORK_RESTRICT_TO_PAIRS sets the default.
    restrict = data.get("restrict_to_pairs")
    if restrict is None:
        restrict = NETWORK_RESTRICT_TO_PAIRS_DEFAULT
    if not isinstance(restrict, bool):
        return jsonify({"error": "restrict_to_pairs must be true or false"}), 400
    if restrict and not resolved_pairs:
        return jsonify({
            "error": "restrict_to_pairs requires pairs -- there is nothing to "
                     "restrict the target pools to",
            "hint": "omit restrict_to_pairs for a discovery run over the full reference",
        }), 400

    job_id = str(uuid.uuid4())
    job_dir = _job_path(job_id)
    os.makedirs(job_dir, exist_ok=True)

    if resolved_pairs:
        with open(os.path.join(job_dir, "pairs.json"), "w") as f:
            json.dump({"pairs": resolved_pairs}, f, indent=2)

    pool_target_files = None
    if restrict:
        pool_target_files = _write_pool_target_files(job_id, resolved_pairs)
        logger.info("network job restricted to pairs job_id=%s gene_targets=%d lncrna_targets=%d",
                    job_id, pool_target_files["counts"]["gene"],
                    pool_target_files["counts"]["lncrna"])

    meta = {
        "job_id": job_id,
        "status": "queued",
        "created_at": int(time.time()),
        "mirna_ids": mirna_ids,
        "tools": tools,
        "workflow": NETWORK_WORKFLOW,
        "genome": genome,
        "cores": cores,
        "pair_count": len(resolved_pairs),
        # Score denominators, frozen at submit time: the tool list is immutable
        # for the job's life, so the score stays reproducible from the manifest.
        "tool_totals": _network_tool_totals(tools),
        "pre_ids": pre_ids,
        "shifts": shifts,
        "modifications": modifications,
        "variants": variants,
        "mirna_variants": mirna_variants,
        "restrict_to_pairs": restrict,
        "pool_target_files": (pool_target_files or {}).get("paths"),
        # Which gene_mapping release labels this job's targets (provenance).
        "reference_mapping_version": reference_mapping_version(),
    }
    _write_meta(job_id, meta)
    task = run_job.delay(job_id)
    meta["task_id"] = task.id
    _write_meta(job_id, meta)
    logger.info("network job queued job_id=%s mirnas=%d tools=%s genome=%s pairs=%d",
                job_id, len(mirna_ids), tools, genome, len(resolved_pairs))
    return jsonify({"job_id": job_id, "task_id": task.id}), 202


_VALIDATE_TARGET_TYPES = ("gene", "lncrna")
MAX_VALIDATE_TARGETS = int(os.environ.get("ISOTAR_MAX_VALIDATE_TARGETS", "5000"))


@app.route("/api/v1/targets/validate", methods=["POST"])
def validate_targets():
    """Check whether user-supplied targets exist in our reference data.

    body: {targets:[...], genome:"hg38", target_type:"gene"|"lncrna"}
    ->    {genome, species, target_type, results:[{target,valid,matched_by,...}],
           valid_count, invalid:[...]}
    'gene' resolves gene symbols, Ensembl/FlyBase/WormBase gene and transcript
    ids, and RefSeq accessions through gene_mapping / ensembl_lookup; each
    result also carries symbol, refseq_count and, when invalid, a reason (see
    target_resolver). 'lncrna' checks Ensembl/FlyBase/WormBase lncRNA
    transcript & gene ids. Read-only: creates no job state."""
    data = request.get_json(force=True, silent=True) or {}
    targets = data.get("targets")
    genome = data.get("genome", "hg38")
    target_type = data.get("target_type", "gene")

    if target_type not in _VALIDATE_TARGET_TYPES:
        return jsonify({"error": "target_type must be one of {}".format(
            list(_VALIDATE_TARGET_TYPES))}), 400
    if (not isinstance(targets, list) or not targets
            or not all(isinstance(t, str) for t in targets)):
        return jsonify({"error": "targets must be a non-empty list of strings"}), 400
    if len(targets) > MAX_VALIDATE_TARGETS:
        return jsonify({"error": "too many targets (max {})".format(MAX_VALIDATE_TARGETS),
                        "max_targets": MAX_VALIDATE_TARGETS}), 400

    try:
        if target_type == "lncrna":
            out = _validate_lncrna_targets(targets, genome)
        else:
            out = _validate_gene_targets(targets, genome)
    except Exception:
        logger.exception("target validation failed target_type=%s genome=%s",
                         target_type, genome)
        return jsonify({"error": "internal error during target validation"}), 500

    out["genome"] = genome
    out["target_type"] = target_type
    logger.info("validated %d targets target_type=%s genome=%s valid=%d",
                len(targets), target_type, genome, out["valid_count"])
    return jsonify(out)


@app.route("/api/v1/jobs", methods=["POST"])
def submit_job():
    data = request.get_json(force=True, silent=True) or {}
    tools = data.get("tools", [])
    workflow = data.get("workflow", "mir-target")

    # The Network workflow takes a list of miRNAs (not a single mirna_id) and
    # optional (gene, lncRNA) pairs, so it has its own validation/enqueue path.
    if workflow == NETWORK_WORKFLOW:
        return _submit_network_job(data, tools)

    mirna_id = data.get("mirna_id")
    mirna_seq = data.get("mirna_seq")
    modifications = data.get("modifications", [])
    shift = data.get("shift")
    pre_id = data.get("pre_id")
    targets = data.get("targets")

    if not tools or not mirna_id:
        logger.warning("job rejected: missing tools or mirna_id")
        return jsonify({"error": "tools and mirna_id are required"}), 400

    if workflow not in _WORKFLOW_TARGET_TYPE:
        return jsonify({"error": "workflow must be one of {}".format(
            sorted(_WORKFLOW_TARGET_TYPE))}), 400
    if workflow == "mir-lncrna":
        bad = [t for t in tools if t in LNCRNA_INCOMPATIBLE_TOOLS]
        if bad:
            return jsonify({
                "error": "tools {} are not supported for the miR-LncRNA workflow".format(bad),
                "hint": "TargetScan/PITA only work on 3' UTR (gene) targets",
            }), 400

    ts_err = _reject_targetscan_genome(tools, data.get("genome", "hg38"))
    if ts_err:
        logger.warning("job rejected: targetscan unavailable genome=%s",
                       data.get("genome", "hg38"))
        return jsonify(ts_err), 400

    if not isinstance(modifications, list):
        logger.warning("job rejected: modifications not a list mirna_id=%s", mirna_id)
        return jsonify({"error": "modifications must be a list of strings"}), 400

    if shift is not None and not isinstance(shift, str):
        logger.warning("job rejected: invalid shift mirna_id=%s shift=%s", mirna_id, shift)
        return jsonify({"error": "shift must be a string in format 'left|right' (e.g. '-4|-6')"}), 400

    # Custom miRNA: a raw sequence supplied alongside the (free-form) mirna_id
    # label. When present it bypasses the miRBase lookup; modifications/shift do
    # not apply to a custom sequence, so they are ignored downstream.
    if mirna_seq is not None:
        # The custom name flows into the FASTA header and downstream output
        # filenames (<header>_<tool>_results.txt), so constrain it to a safe
        # charset -- no spaces or path separators.
        if not isinstance(mirna_id, str) or not re.match(r'^[A-Za-z0-9._-]+$', mirna_id):
            logger.warning("job rejected: invalid custom mirna_id=%r", mirna_id)
            return jsonify({
                "error": "mirna_id must contain only letters, digits, '.', '_' or '-' "
                         "(no spaces or path separators) for a custom miRNA sequence",
            }), 400
        mirna_seq, seq_err = _validate_mirna_seq(mirna_seq)
        if seq_err:
            msg, status = seq_err
            logger.warning("job rejected: %s mirna_id=%s", msg, mirna_id)
            return jsonify({"error": msg}), status
    else:
        # Refuse a variant that cannot be built now, with the reason, instead
        # of letting the job run the wild type alone and report success.
        op_err = _check_mirna_operations(mirna_id, modifications, shift, pre_id)
        if op_err:
            logger.warning("job rejected: variant cannot be built mirna_id=%s error=%s",
                           mirna_id, op_err)
            return jsonify({
                "error": "the requested miRNA variant cannot be built: {}".format(op_err),
                "hint": "modification positions count from the first base of the mature "
                        "sequence (after any shift); the original base must match",
            }), 400

    if targets is not None:
        if not isinstance(targets, list) or not targets or not all(isinstance(g, str) for g in targets):
            return jsonify({"error": "targets must be a non-empty list of target id strings"}), 400

    cores, cores_err = validate_cores(data.get("cores"))
    if cores_err:
        msg, status = cores_err
        logger.warning("job rejected: %s mirna_id=%s cores=%r", msg, mirna_id, data.get("cores"))
        return jsonify({"error": msg, "max_cores_per_job": MAX_CORES_PER_JOB}), status

    genome = data.get("genome", "hg38")
    target_type = _WORKFLOW_TARGET_TYPE[workflow]

    # Resolve/validate targets before creating any job state so a 400 leaves no
    # orphan dir. gene -> RefSeq accessions filtered from the 3' UTR reference;
    # lncrna -> normalized transcript/gene ids filtered from the lncRNA reference.
    # Strict: any unknown target rejects the whole job.
    target_tokens = None
    target_resolution = None
    if targets:
        if target_type == "lncrna":
            vres = _validate_lncrna_targets(targets, genome)
            if vres["invalid"]:
                logger.warning("job rejected: unknown lncRNA targets unknown=%s species=%s",
                               vres["invalid"], vres["species"])
                return jsonify({
                    "error": "unresolved targets",
                    "unresolved": vres["invalid"],
                    "reasons": {r["target"]: r["reason"]
                                for r in vres["results"] if not r["valid"]},
                    "hint": "lncRNA transcript ids, gene ids or gene symbols not found "
                            "for species {}".format(vres["species"]),
                }), 400
            # Transcript/gene ids as normalized, symbols replaced by their gene
            # ids: filter_lncrna_fasta keeps a record when its transcript OR
            # gene is listed, so a gene id selects every transcript.
            target_tokens = vres["resolved"]
            target_resolution = [
                {"target": r["target"], "matched_by": r["matched_by"],
                 "genes": r["genes"], "symbol": r["symbol"],
                 "transcript_count": r["transcript_count"]}
                for r in vres["results"]]
        else:
            target_details = []
            accessions, unresolved = _resolve_targets(targets, genome, details=target_details)
            if unresolved:
                logger.warning("job rejected: unresolved targets unresolved=%s species=%s",
                               unresolved, _genome_to_species(genome))
                reasons = {d["target"]: d["reason"] for d in target_details}
                return jsonify({
                    "error": "unresolved targets",
                    "unresolved": unresolved,
                    "reasons": [{"target": t, "reason": reasons.get(t)} for t in unresolved],
                    "hint": "targets must be gene symbols or Ensembl gene / transcript ids "
                            "present for species {}".format(_genome_to_species(genome)),
                }), 400
            if not accessions:
                return jsonify({"error": "targets resolved to zero RefSeq accessions"}), 400
            target_tokens = sorted(accessions)
            # What each requested target expanded to (the RefSeq ids are in
            # targets.txt): provenance for gene- vs transcript-level selection.
            target_resolution = [{k: d[k] for k in ("target", "matched_by", "symbol", "refseq_count")}
                                 for d in target_details]

    job_id = str(uuid.uuid4())
    job_dir = _job_path(job_id)
    os.makedirs(job_dir, exist_ok=True)

    target_file = None
    if target_tokens:
        target_file = os.path.join(job_dir, "targets.txt")
        with open(target_file, "w") as f:
            for tok in target_tokens:
                f.write(tok + "\n")
        logger.info("resolved %d target tokens to %d %s identifiers job_id=%s",
                    len(targets), len(target_tokens), target_type, job_id)

    meta = {
        "job_id": job_id,
        "status": "queued",
        "created_at": int(time.time()),
        "mirna_id": mirna_id,
        "mirna_seq": mirna_seq,
        "tools": tools,
        "workflow": workflow,
        "genome": genome,
        "cores": cores,
        "modifications": modifications,
        "shift": shift,
        "pre_id": pre_id,
        "targets": targets,
        "target_file": target_file,
        "target_resolution": target_resolution,
        # Which gene_mapping release labels this job's targets and resolved
        # its gene-symbol targets (provenance).
        "reference_mapping_version": reference_mapping_version(),
    }
    _write_meta(job_id, meta)
    task = run_job.delay(job_id)
    meta["task_id"] = task.id
    _write_meta(job_id, meta)
    logger.info("job queued job_id=%s mirna_id=%s tools=%s genome=%s",
                job_id, mirna_id, tools, data.get("genome", "hg38"))
    return jsonify({"job_id": job_id, "task_id": task.id}), 202


def _demo_refusal(job_id, action):
    """409 for a request that would change or remove a demo job, else None.
    Demo jobs (app_v1/demo_jobs.py) are shared by every visitor; enrichment
    and verification write into the job directory, so one visitor's run would
    replace what everyone else sees."""
    if not is_demo_job(BASE_DIR, job_id):
        return None
    logger.info("refused %s on demo job job_id=%s", action, job_id)
    return jsonify({
        "error": "demo jobs are read-only",
        "action": action,
        "hint": "Run the same analysis as your own job to change it.",
    }), 409


@app.route("/api/v1/jobs/estimate", methods=["POST"])
def estimate_job_runtime():
    """Rough compute-time estimate for a job described like a submission
    (workflow, genome, tools, cores, modifications/shift or variants, targets,
    restrict_to_pairs). Seconds per tool and in total, from finished jobs'
    timings when the server has them, else built-in defaults; see
    app_v1/runtime_estimate.py. Queue wait is not included."""
    data = request.get_json(force=True, silent=True) or {}
    workflow = data.get("workflow") or "mir-target"
    if workflow not in runtime_estimate.WORKFLOW_POOLS:
        return jsonify({"error": "unknown workflow", "workflow": workflow}), 400
    tools = data.get("tools")
    if not isinstance(tools, list) or not tools or \
            not all(isinstance(t, str) and t for t in tools):
        return jsonify({"error": "tools must be a non-empty list of tool names"}), 400
    cores, cores_err = validate_cores(data.get("cores"))
    if cores_err:
        return jsonify({"error": cores_err}), 400
    genome = data.get("genome") or "hg38"
    if workflow == NETWORK_WORKFLOW:
        restrict = data.get("restrict_to_pairs")
        if restrict is None:
            restrict = NETWORK_RESTRICT_TO_PAIRS_DEFAULT
        filtered = bool(restrict) and bool(data.get("pairs"))
    else:
        targets = data.get("targets")
        filtered = bool(targets) if isinstance(targets, list) else bool(data.get("target_count"))
    sequences = runtime_estimate.count_sequences(data)
    out = runtime_estimate.estimate(
        workflow, genome, list(dict.fromkeys(tools)), cores, sequences, filtered,
        history=runtime_estimate.history_for(BASE_DIR))
    resp = jsonify(out)
    resp.headers["Cache-Control"] = "no-store"
    return resp


@app.route("/api/v1/jobs/demo", methods=["GET"])
def list_demo_jobs():
    """One succeeded job per workflow, registered with
    `python3.6 -m app_v1.demo_jobs mark <job_id>`; empty until then."""
    resp = jsonify({"demo_jobs": _demo_jobs(BASE_DIR)})
    resp.headers["Cache-Control"] = "no-store"
    return resp


@app.route("/api/v1/jobs/<job_id>", methods=["GET"])
def job_status(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    meta = _load_meta(job_id)
    if is_demo_job(BASE_DIR, job_id):
        meta["demo"] = True
    progress = _load_progress(job_id)
    if progress is not None:
        meta["progress"] = progress
    if meta.get("status") == "succeeded":
        warnings = _job_variant_warnings(job_id, meta)
        warnings += targetscan_warnings(meta, meta.get("result_path"))
        if warnings:
            meta["warnings"] = warnings
    resp = jsonify(meta)
    resp.headers["Cache-Control"] = "no-store"
    return resp


def _job_variant_warnings(job_id, meta):
    """Requested variants missing from the job's mirna.fa (see variant_check).
    Jobs from before submit-time validation could silently run WT only."""
    if not requested_variants(meta):
        return []
    fasta = os.path.join(_job_path(job_id), "mirna.fa")
    try:
        with open(fasta, "r") as fh:
            headers = [line for line in fh if line.startswith(">")]
    except (IOError, OSError):
        return []
    return variant_warnings(meta, headers)


@app.route("/api/v1/jobs/<job_id>/result", methods=["GET"])
def job_result(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    meta = _load_meta(job_id)
    if meta.get("status") != "succeeded":
        logger.warning("result requested but job not succeeded job_id=%s status=%s",
                       job_id, meta.get("status"))
        return jsonify({"error": "job not completed", "status": meta.get("status")}), 409

    output_dir = meta.get("result_path")
    if not output_dir or not os.path.exists(output_dir):
        logger.error("result directory missing job_id=%s result_path=%s", job_id, output_dir)
        return jsonify({"error": "result not found"}), 404

    # Query parameters
    view    = request.args.get("view", "genes")
    sort_by = request.args.get("sortBy") or ("status" if view == "compare" else "tool_count")
    order   = request.args.get("ascendOrDescend", "desc")
    keyword = request.args.get("keyword", "").strip() or None
    try:
        offset = int(request.args.get("offset", 0))
        number = int(request.args.get("number", 20))
    except ValueError:
        return jsonify({"error": "offset and number must be integers"}), 400

    if order.lower() not in ("asc", "desc", "ascend", "descend"):
        return jsonify({"error": "ascendOrDescend must be asc or desc"}), 400
    if offset < 0 or number < 1 or number > 1000:
        return jsonify({"error": "offset must be >= 0 and number must be between 1 and 1000"}), 400

    # A job with a shift or base modification runs the WT and each variant as
    # separate records, and result.db keeps their hits apart. `sequence`
    # (repeatable) picks the records to show; absent, the WT records -- the
    # union would present a target list no single sequence produced.
    # `view=compare` instead classifies every target of a WT/variant pair.
    sequences = [s for s in request.args.getlist("sequence") if s.strip()] or None
    status = request.args.get("status", "").strip() or None
    wt = request.args.get("wt", "").strip()
    variant = request.args.get("variant", "").strip()
    if view not in ("genes", "compare"):
        return jsonify({"error": "view must be genes or compare"}), 400
    if view == "compare":
        if not wt or not variant:
            return jsonify({"error": "view=compare needs wt and variant (sequence ids "
                                     "from the result's sequences list)"}), 400
        if wt.split(",")[0] != variant.split(",")[0]:
            return jsonify({"error": "wt and variant must be records of the same miRNA"}), 400
        if sort_by not in ("status", "gene_label", "delta"):
            return jsonify({"error": "sortBy must be status, gene_label or delta for view=compare"}), 400
        if status is not None and status not in COMPARE_STATUSES:
            return jsonify({"error": "status must be one of: {}".format(", ".join(COMPARE_STATUSES))}), 400
    elif sort_by not in ("gene_label", "tool_count"):
        return jsonify({"error": "sortBy must be gene_label or tool_count"}), 400

    # A network job predicts against two target pools, each in its own output
    # subdirectory with its own parameters file -- there is no single result set
    # at the top level, so `pool` says which one to read. Previously this fell
    # through to the single-pool path and raised looking for a
    # mirna_prediction_parameters.json that a network job never writes there,
    # surfacing as a 500. Required rather than defaulted: silently answering for
    # one pool would present half the job's results as if they were all of them.
    pool = request.args.get("pool")
    is_network = meta.get("workflow") == NETWORK_WORKFLOW
    if is_network:
        if pool not in _NETWORK_POOLS:
            return jsonify({
                "error": "pool is required for the mir-network workflow and must be "
                         "one of: {}".format(", ".join(_NETWORK_POOLS)),
                "pools": list(_NETWORK_POOLS),
                "hint": "for the gene <-> miRNA <-> lncRNA graph itself, use "
                        "/api/v1/jobs/{}/network".format(job_id),
            }), 400
        pool_dir = os.path.join(output_dir, pool)
        if not os.path.exists(pool_dir):
            logger.error("result pool missing job_id=%s pool=%s", job_id, pool)
            return jsonify({"error": "result not found for pool {}".format(pool)}), 404
    elif pool is not None:
        return jsonify({
            "error": "pool applies only to the mir-network workflow",
        }), 400

    try:
        # lncRNA results are aggregated by transcript ID with no gene mapping
        # (see lncrna_results.py); the gene flow uses the RefSeq/symbol parser.
        # A network job's lncrna pool is the same shape as a mir-lncrna run, and
        # its gene pool the same shape as mir-target, so each reuses that
        # builder against the pool directory.
        if is_network:
            if pool == "lncrna":
                db_path = ensure_lncrna_db(pool_dir)
            else:
                db_path = ensure_db(pool_dir)
        elif meta.get("workflow") == "mir-lncrna":
            db_path = ensure_lncrna_db(output_dir)
        else:
            db_path = ensure_db(output_dir)
        if view == "compare":
            data = compare_genes(db_path, wt, variant, status=status, keyword=keyword,
                                 sort_by=sort_by, order=order, offset=offset, number=number)
        else:
            data = query_genes(db_path, sort_by=sort_by, order=order,
                               offset=offset, number=number, keyword=keyword,
                               sequences=sequences)
        data["sequences"] = list_sequences(db_path)
    except Exception as e:
        logger.error("result processing failed job_id=%s error=%s", job_id, e)
        return jsonify({"error": "result processing failed: {}".format(str(e))}), 500

    data.update({
        "job_id":  job_id,
        "view":    view,
        "sort_by": sort_by,
        "order":   order,
        "offset":  offset,
        "number":  number,
        "keyword": keyword,
    })
    if is_network:
        data["pool"] = pool
    logger.info("result queried job_id=%s pool=%s view=%s sequences=%s sort_by=%s order=%s offset=%d number=%d keyword=%s total=%d total_genes=%d",
                job_id, pool, view, sequences, sort_by, order, offset, number, keyword, data["total"], data["total_genes"])
    return jsonify(data)


@app.route("/api/v1/jobs/<job_id>/network", methods=["GET"])
def job_network(job_id):
    """Tripartite gene <-> miRNA <-> lncRNA network for a mir-network job.

    Builds (and caches) network.db from both prediction pools, then shapes the
    graph: with user (gene, lncRNA) pairs it returns only the ceRNA co-target
    bridges; without pairs it returns a bounded discovery graph over the
    top-degree genes/lncRNAs (topGenes/topLncrna query params)."""
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    meta = _load_meta(job_id)
    if meta.get("workflow") != NETWORK_WORKFLOW:
        return jsonify({"error": "network is only available for the mir-network workflow"}), 400
    if meta.get("status") != "succeeded":
        logger.warning("network requested but job not succeeded job_id=%s status=%s",
                       job_id, meta.get("status"))
        return jsonify({"error": "job not completed", "status": meta.get("status")}), 409

    output_dir = meta.get("result_path")
    if not output_dir or not os.path.exists(output_dir):
        logger.error("result directory missing job_id=%s result_path=%s", job_id, output_dir)
        return jsonify({"error": "result not found"}), 404

    try:
        top_genes = int(request.args.get("topGenes", DEFAULT_TOP_GENES))
        top_lncrna = int(request.args.get("topLncrna", DEFAULT_TOP_LNCRNA))
    except ValueError:
        return jsonify({"error": "topGenes and topLncrna must be integers"}), 400
    if top_genes < 1 or top_lncrna < 1:
        return jsonify({"error": "topGenes and topLncrna must be >= 1"}), 400

    pairs = load_pairs(_job_path(job_id))
    # Jobs created before tool_totals was recorded fall back to their tool list,
    # and failing that to compute_network's full-tool-set defaults.
    tool_totals = meta.get("tool_totals")
    if not tool_totals and meta.get("tools"):
        tool_totals = _network_tool_totals(meta["tools"])
    try:
        data = build_network(output_dir, pairs=pairs,
                             top_genes=top_genes, top_lncrna=top_lncrna,
                             tool_totals=tool_totals)
    except Exception as e:
        logger.error("network build failed job_id=%s error=%s", job_id, e)
        return jsonify({"error": "network build failed: {}".format(str(e))}), 500

    data["job_id"] = job_id
    summary = data.get("summary", {})
    logger.info("network queried job_id=%s mode=%s genes=%s mirnas=%s lncrnas=%s edges=%s pairs=%s",
                job_id, data.get("mode"), summary.get("gene_count"), summary.get("mirna_count"),
                summary.get("lncrna_count"), summary.get("edge_count"), summary.get("pair_count"))
    resp = jsonify(data)
    resp.headers["Cache-Control"] = "no-store"
    return resp


def _enrichment_artifacts(job_dir):
    """Enrichment outputs living in the job dir, as (abs_path, name_in_zip).

    Enrichment is optional and runs *after* the job succeeds (POST
    .../enrichment), writing into the job dir rather than the result dir:
    gene_list.csv (the genes the user submitted, written by the API),
    <gene_set>.<organism>.enrichr.reports.txt (one per database, written by
    gseapy) and enrichment_dotplot.png. Returned empty when enrichment has not
    been run."""
    artifacts = []
    for name in ("gene_list.csv", "enrichment_dotplot.png"):
        path = os.path.join(job_dir, name)
        if os.path.exists(path):
            artifacts.append((path, name))
    for path in sorted(glob.glob(os.path.join(job_dir, "*.enrichr.reports.txt"))):
        artifacts.append((path, os.path.basename(path)))
    return artifacts


def _verification_artifacts(job_dir):
    """(abs_path, name) of a completed verification's tables, for the result zip.
    Only the tables: progress and the review log stay out."""
    vdir = verification.verification_dir(job_dir)
    out = []
    for name in ("verification.tsv", "verification.json", "triplets.tsv", "verdicts.tsv"):
        path = os.path.join(vdir, name)
        if os.path.exists(path):
            out.append((path, name))
    return out


_RESULT_ARTIFACT_NAMES = ("result.db", "lncrna_result.db", "network.db",
                          "predictions.csv", "lncrna_predictions.csv")


def _result_artifacts(result_dir):
    """(path, name) of every parsed result file under result_dir -- at the top
    level for a single-pool job, inside output/<pool>/ for a network job."""
    out = []
    for root, _dirs, files in os.walk(result_dir):
        for name in files:
            if name in _RESULT_ARTIFACT_NAMES:
                out.append((os.path.join(root, name), name))
    return out


@app.route("/api/v1/jobs/<job_id>/result/download", methods=["GET"])
def job_result_download(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    meta = _load_meta(job_id)
    if meta.get("status") != "succeeded":
        return jsonify({"error": "job not completed", "status": meta.get("status")}), 409

    result_dir = meta.get("result_path")
    if not result_dir or not os.path.exists(result_dir):
        return jsonify({"error": "result not found"}), 404

    job_dir = _job_path(job_id)
    enrichment = _enrichment_artifacts(job_dir)
    verification_files = _verification_artifacts(job_dir)

    archive_path = os.path.join(job_dir, "result.zip")
    # The archive is cached, but enrichment and verification can be run (or
    # re-run) long after the first download. Rebuild whenever one of their
    # artifacts is newer than the cached zip, otherwise a user who downloaded
    # before running them keeps getting a zip without them -- and one who
    # re-ran keeps getting the superseded results.
    # The parsed result files are lazily built and rebuilt when their schema
    # changes, so they too can be newer than a cached zip.
    stale = False
    later = enrichment + verification_files + _result_artifacts(result_dir)
    if os.path.exists(archive_path) and later:
        archive_mtime = os.path.getmtime(archive_path)
        stale = any(os.path.getmtime(p) > archive_mtime for p, _ in later)

    if stale or not os.path.exists(archive_path):
        # Build the archive ourselves (instead of shutil.make_archive) so we
        # can also include files that live in the job dir (sibling of
        # result_dir), not inside result_dir itself: targets.txt plus the run
        # inputs job.json and mirna.fa, and the enrichment outputs. Inside the
        # zip, mirror result_dir/* at the top level (matching
        # shutil.make_archive's layout) and place those sibling files
        # alongside it, with enrichment under its own directory.
        with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as zf:
            for root, _dirs, files in os.walk(result_dir):
                for name in files:
                    abs_path = os.path.join(root, name)
                    zf.write(abs_path, os.path.relpath(abs_path, result_dir))
            for sibling in ("targets.txt", "job.json", "mirna.fa"):
                sibling_path = os.path.join(job_dir, sibling)
                if os.path.exists(sibling_path):
                    zf.write(sibling_path, sibling)
            for abs_path, name in enrichment:
                zf.write(abs_path, os.path.join("enrichment", name))
            for abs_path, name in verification_files:
                zf.write(abs_path, os.path.join("verification", name))

    logger.info("result downloaded job_id=%s enrichment_files=%d verification_files=%d",
                job_id, len(enrichment), len(verification_files))
    return send_file(archive_path, as_attachment=True, download_name="{}_result.zip".format(job_id))


@app.route("/api/v1/jobs/<job_id>/enrichment", methods=["POST"])
def job_enrichment(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    refused = _demo_refusal(job_id, "enrichment")
    if refused:
        return refused

    data = request.get_json(force=True, silent=True) or {}
    # genes is optional. Without it the task enriches the job's own predicted
    # genes, so the request stays a few bytes: a gene list in the body (44 KB
    # for ~4,700 genes) is rejected by the institutional proxy in front of the
    # public site with 413 before it ever reaches isoTar.
    genes = data.get("genes")
    organism = data.get("organism", "Human")
    cutoff = data.get("cutoff", 0.05)
    # Which of the job's records to collect genes from (a sequence id from the
    # result's sequences list). Absent, the WT records: a variant's
    # hypothetical targets never leak into the canonical miRNA's enrichment.
    sequence = data.get("sequence")

    if genes is not None and (
            not isinstance(genes, list) or not genes
            or not all(isinstance(g, str) for g in genes)):
        return jsonify({"error": "genes, when given, must be a non-empty list of gene symbols",
                        "hint": "omit genes to use the job's own predicted genes"}), 400
    if sequence is not None and (not isinstance(sequence, str) or not sequence.strip()):
        return jsonify({"error": "sequence, when given, must be a sequence id string"}), 400
    if sequence is not None and genes is not None:
        return jsonify({"error": "sequence applies only when the job's own genes are enriched",
                        "hint": "omit genes to use the job's own predicted genes"}), 400

    try:
        cutoff = float(cutoff)
    except (TypeError, ValueError):
        return jsonify({"error": "cutoff must be a number"}), 400

    if genes is None:
        meta = _load_meta(job_id)
        if meta.get("workflow", "mir-target") != "mir-target":
            return jsonify({
                "error": "enrichment of the job's own genes is only available for mir-target jobs",
                "hint": "mir-lncrna predicts lncRNAs, which have no gene symbols; pass genes "
                        "explicitly to enrich another gene list",
            }), 400
        if meta.get("status") != "succeeded":
            return jsonify({"error": "job not completed", "status": meta.get("status")}), 409

    job_dir = _job_path(job_id)
    current = enrichment_state.read_status(job_dir)
    if enrichment_state.is_active(current):
        return jsonify({"error": "enrichment already in progress for this job",
                        "status": current.get("status")}), 409

    gene_list_csv = os.path.join(job_dir, "gene_list.csv")
    if genes is not None:
        _write_gene_list(gene_list_csv, genes)

    # A re-run must never show, or zip, the previous run's reports.
    enrichment_state.clear_artifacts(job_dir)
    # gene_count is filled in by the task when it collects the job's genes.
    params = {"organism": organism, "cutoff": cutoff,
              "gene_source": "request" if genes is not None else "job",
              "gene_count": len(genes) if genes is not None else None,
              "sequence": sequence.strip() if sequence is not None else None}
    enrichment_state.write_status(job_dir, {
        "status": "queued", "params": params, "queued_at": int(time.time()),
        "started_at": None, "finished_at": None, "error": None, "stderr": None,
    })
    task = run_enrichment_task.apply_async(args=[job_id, params], queue=ENRICHMENT_QUEUE)
    logger.info("enrichment queued job_id=%s task_id=%s gene_source=%s genes=%s organism=%s cutoff=%s",
                job_id, task.id, params["gene_source"], params["gene_count"], organism, cutoff)
    return jsonify({"job_id": job_id, "status": "queued", "task_id": task.id,
                    "params": params}), 202


def _write_gene_list(path, genes):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["gene_label"])
        for gene in genes:
            writer.writerow([gene])


@celery_app.task(bind=True)
def run_enrichment_task(self, job_id, params):
    """Run v2/enrichment_analysis.py over the job's gene_list.csv and record
    the outcome in enrichment_status.json; GET .../enrichment reports it.

    With params["gene_source"] == "job" the gene list is first collected from
    the job's own predictions (result.db, built here if needed -- which is why
    this happens in the task, not the request)."""
    job_dir = _job_path(job_id)
    enrichment_state.update_status(job_dir, status="running", started_at=int(time.time()))
    logger.info("enrichment started job_id=%s params=%s", job_id, params)
    if params.get("gene_source") == "job":
        try:
            output_dir = _load_meta(job_id).get("result_path")
            if not output_dir or not os.path.exists(output_dir):
                raise RuntimeError("the job's prediction results were not found")
            wanted = [params["sequence"]] if params.get("sequence") else None
            genes = gene_labels(ensure_db(output_dir), sequences=wanted)
            if not genes:
                raise RuntimeError("the job has no predicted targets with a gene symbol"
                                   + (" for sequence {}".format(wanted[0]) if wanted else ""))
            _write_gene_list(os.path.join(job_dir, "gene_list.csv"), genes)
        except Exception as e:  # noqa: BLE001 -- the task must record, not propagate
            logger.error("enrichment gene collection failed job_id=%s error=%s", job_id, e)
            enrichment_state.update_status(
                job_dir, status="failed", finished_at=int(time.time()),
                error="could not collect the job's predicted genes: {}".format(e))
            return
        params = dict(params, gene_count=len(genes))
        enrichment_state.update_status(job_dir, params=params)
        logger.info("enrichment collected %d genes from job_id=%s", len(genes), job_id)
    # -u: unbuffered, so the worker log shows progress as it happens. Only
    # stderr is captured, to report a failure; its tail is capped so a runaway
    # traceback cannot bloat the status file.
    cmd = [
        "python3.6", "-u", "/opt/v2/enrichment_analysis.py",
        "-f", os.path.join(job_dir, "gene_list.csv"),
        "-o", params["organism"],
        "-c", str(params["cutoff"]),
        "-d", job_dir,
    ]
    try:
        subprocess.run(cmd, check=True, stderr=subprocess.PIPE,
                       universal_newlines=True, timeout=ENRICHMENT_TIMEOUT)
    except subprocess.CalledProcessError as e:
        stderr_tail = (e.stderr or "")[-8192:].strip()
        logger.error("enrichment failed job_id=%s rc=%s\nstderr=%s",
                     job_id, e.returncode, stderr_tail)
        enrichment_state.update_status(
            job_dir, status="failed", finished_at=int(time.time()),
            error="enrichment analysis failed (exit code {})".format(e.returncode),
            stderr=stderr_tail)
        return
    except subprocess.TimeoutExpired:
        logger.error("enrichment timed out job_id=%s after %ss", job_id, ENRICHMENT_TIMEOUT)
        enrichment_state.update_status(
            job_dir, status="failed", finished_at=int(time.time()),
            error="enrichment did not finish within {} seconds".format(ENRICHMENT_TIMEOUT))
        return
    except Exception as e:  # noqa: BLE001 -- the task must record, not propagate
        logger.error("enrichment failed job_id=%s error=%s", job_id, e)
        enrichment_state.update_status(
            job_dir, status="failed", finished_at=int(time.time()), error=str(e))
        return

    enrichment_state.update_status(job_dir, status="succeeded", finished_at=int(time.time()))
    logger.info("enrichment succeeded job_id=%s", job_id)


def _parse_enrichr_report(path):
    rows = []
    with open(path, "r") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            entry = {
                "term": row.get("Term"),
                "overlap": row.get("Overlap"),
                "p_value": _to_float(row.get("P-value")),
                "adjusted_p_value": _to_float(row.get("Adjusted P-value")),
                "odds_ratio": _to_float(row.get("Odds Ratio")),
                "combined_score": _to_float(row.get("Combined Score")),
                "genes": [g for g in (row.get("Genes") or "").split(";") if g],
            }
            rows.append(entry)
    return rows


def _to_float(value):
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


@app.route("/api/v1/jobs/<job_id>/enrichment", methods=["GET"])
def get_job_enrichment(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404

    job_dir = _job_path(job_id)
    state = enrichment_state.read_status(job_dir)
    if state is None:
        return jsonify({"error": "enrichment has not been run for this job"}), 404

    # databases/has_dotplot are always present (empty until the run succeeds)
    # so a client written for the old synchronous API still parses the reply.
    payload = {
        "job_id": job_id,
        "status": state.get("status"),
        "params": state.get("params"),
        "queued_at": state.get("queued_at"),
        "started_at": state.get("started_at"),
        "finished_at": state.get("finished_at"),
        "error": state.get("error"),
        "stderr": state.get("stderr"),
        "databases": {},
        "has_dotplot": False,
    }
    if state.get("status") != "succeeded":
        resp = jsonify(payload)
        resp.headers["Cache-Control"] = "no-store"
        return resp

    report_paths = sorted(glob.glob(os.path.join(job_dir, "*.enrichr.reports.txt")))

    databases = {}
    for path in report_paths:
        fname = os.path.basename(path)
        gene_set = fname.split(".enrichr.reports.txt")[0]
        if "." in gene_set:
            gene_set = gene_set.rsplit(".", 1)[0]
        try:
            databases[gene_set] = _parse_enrichr_report(path)
        except Exception as e:
            logger.error("failed to parse enrichment report job_id=%s file=%s error=%s",
                         job_id, fname, e)
            databases[gene_set] = []

    payload["databases"] = databases
    payload["has_dotplot"] = os.path.exists(os.path.join(job_dir, "enrichment_dotplot.png"))
    logger.info("enrichment results queried job_id=%s databases=%d",
                job_id, len(databases))
    resp = jsonify(payload)
    resp.headers["Cache-Control"] = "no-store"
    return resp


@app.route("/api/v1/jobs/<job_id>/enrichment/dotplot", methods=["GET"])
def get_job_enrichment_dotplot(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    dotplot_path = os.path.join(_job_path(job_id), "enrichment_dotplot.png")
    if not os.path.exists(dotplot_path):
        return jsonify({"error": "dotplot not found"}), 404
    return send_file(dotplot_path, mimetype="image/png")


@app.route("/api/v1/jobs/<job_id>/kill", methods=["POST"])
def kill_job(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    refused = _demo_refusal(job_id, "kill")
    if refused:
        return refused
    meta = _load_meta(job_id)
    if meta.get("status") not in ("queued", "running"):
        logger.warning("kill requested but job not killable job_id=%s status=%s",
                       job_id, meta.get("status"))
        return jsonify({"error": "job is not killable", "status": meta.get("status")}), 409
    task_id = meta.get("task_id")
    if task_id:
        celery_app.control.revoke(task_id, terminate=True, signal="SIGTERM")
    meta["status"] = "killed"
    meta["finished_at"] = int(time.time())
    _write_meta(job_id, meta)
    logger.info("job killed job_id=%s", job_id)
    return jsonify({"job_id": job_id, "status": "killed"}), 200


@app.route("/api/v1/jobs/<job_id>", methods=["DELETE"])
def delete_job(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    refused = _demo_refusal(job_id, "delete")
    if refused:
        return refused
    shutil.rmtree(_job_path(job_id), ignore_errors=True)
    logger.info("job deleted job_id=%s", job_id)
    return jsonify({"status": "deleted"}), 200


# ---------------------------------------------------------------------------
# Literature verification
# ---------------------------------------------------------------------------

@celery_app.task(bind=True)
def run_verification_task(self, job_id, params):
    """Search PubMed for every triplet of a succeeded mir-network job, then
    (optionally) have the model read the hits. Progress and results live in
    <job>/verification/; see app_v1/verification/pipeline.py."""
    job_dir = _job_path(job_id)
    try:
        meta = _load_meta(job_id)
        output_dir = meta.get("result_path")
        pairs = load_pairs(job_dir)
        tool_totals = meta.get("tool_totals")
        if not tool_totals and meta.get("tools"):
            tool_totals = _network_tool_totals(meta["tools"])
        network = build_network(output_dir, pairs=pairs, tool_totals=tool_totals)
        logger.info("verification started job_id=%s pairs=%d params=%s",
                    job_id, len(network.get("pairs", [])), params)
        result = verification.run_verification(
            job_dir, network, meta.get("genome", "hg38"), params, _verification_config(),
            task_id=self.request.id, log=logger.info)
        logger.info("verification succeeded job_id=%s triplets=%s review=%s",
                    job_id, result["summary"].get("triplets"), result["review"].get("status"))
    except Exception as e:  # noqa: BLE001 -- the task must record, not propagate
        logger.error("verification failed job_id=%s error=%s", job_id, e)
        progress = verification.read_progress(job_dir) or {}
        if progress.get("status") != "failed":
            progress.update({"status": "failed", "step": "failed", "error": str(e),
                             "finished_at": int(time.time())})
            verification.write_progress(job_dir, progress)


@app.route("/api/v1/verification/config", methods=["GET"])
def verification_config():
    """What the deployment can do, so the UI shows only what will work."""
    return jsonify({
        "enabled": bool(os.environ.get("NCBI_API_KEY")),
        "llm_review_available": _verification_llm_available(),
        "model": _verification_config()["model"] if _verification_llm_available() else None,
        "tissues": sorted(VERIFICATION_TISSUES),
        "genomes": list(VERIFICATION_GENOMES),
        "max_triplets": _verification_config()["max_triplets"],
        "max_papers": _verification_config()["max_papers"],
    })


@app.route("/api/v1/jobs/<job_id>/verification", methods=["POST"])
def start_verification(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    refused = _demo_refusal(job_id, "verification")
    if refused:
        return refused
    meta = _load_meta(job_id)
    if meta.get("workflow") != NETWORK_WORKFLOW:
        return jsonify({"error": "verification is only available for the mir-network workflow"}), 400
    if meta.get("status") != "succeeded":
        return jsonify({"error": "job not completed", "status": meta.get("status")}), 409
    genome = meta.get("genome", "hg38")
    if genome not in VERIFICATION_GENOMES:
        return jsonify({"error": "verification supports genomes {} only".format(", ".join(VERIFICATION_GENOMES)),
                        "genome": genome}), 400
    if not os.environ.get("NCBI_API_KEY"):
        return jsonify({"error": "verification is not configured on this server",
                        "hint": "set NCBI_API_KEY and NCBI_EMAIL"}), 503

    data = request.get_json(force=True, silent=True) or {}
    tissue = data.get("tissue", "lung")
    try:
        _terms, tissue_label = resolve_tissue(tissue)
    except ValueError as e:
        return jsonify({"error": str(e)}), 400
    llm_review = data.get("llm_review", False)
    if not isinstance(llm_review, bool):
        return jsonify({"error": "llm_review must be true or false"}), 400
    if llm_review and not _verification_llm_available():
        return jsonify({"error": "model review is not configured on this server",
                        "hint": "set ANTHROPIC_BASE_URL and ANTHROPIC_AUTH_TOKEN, or submit with llm_review false"}), 400

    job_dir = _job_path(job_id)
    progress = verification.read_progress(job_dir)
    if progress and progress.get("status") in ("queued", "running"):
        return jsonify({"error": "verification already in progress", "status": progress.get("status")}), 409

    params = {"tissue": tissue if tissue_label == "custom" else tissue_label, "llm_review": llm_review}
    verification.write_progress(job_dir, {"status": "queued", "step": "queued", "params": params,
                                          "queued_at": int(time.time()), "error": None})
    task = run_verification_task.apply_async(args=[job_id, params], queue=VERIFICATION_QUEUE)
    logger.info("verification queued job_id=%s task_id=%s params=%s", job_id, task.id, params)
    return jsonify({"job_id": job_id, "status": "queued", "task_id": task.id, "params": params}), 202


@app.route("/api/v1/jobs/<job_id>/verification", methods=["GET"])
def get_verification(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    job_dir = _job_path(job_id)
    progress = verification.read_progress(job_dir)
    if progress is None:
        return jsonify({"error": "verification has not been run for this job"}), 404
    payload = dict(progress)
    payload["job_id"] = job_id
    payload["result"] = verification.read_result(job_dir) if progress.get("status") == "succeeded" else None
    resp = jsonify(payload)
    resp.headers["Cache-Control"] = "no-store"
    return resp


@app.route("/api/v1/jobs/<job_id>/verification/download", methods=["GET"])
def download_verification(job_id):
    if not os.path.exists(_job_meta_path(job_id)):
        return jsonify({"error": "job not found"}), 404
    path = verification.result_tsv_path(_job_path(job_id))
    if not os.path.exists(path):
        return jsonify({"error": "verification results not found"}), 404
    return send_file(path, mimetype="text/tab-separated-values", as_attachment=True,
                     download_name="{}_verification.tsv".format(job_id))


if __name__ == "__main__":
    app.run(host="0.0.0.0", port=8080)
