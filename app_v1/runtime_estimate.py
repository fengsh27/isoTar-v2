"""Rough runtime estimate for a job before it is submitted.

POST /api/v1/jobs/estimate takes the fields of a job submission and answers
with seconds per tool and a total, so the wizard can show "about 3 h" next to
the selected tools and suggest a target filter when it is long. Accuracy is
not the goal; the right order of magnitude is.

How a job spends its time (v2/mirna_predicting.py):

- Tools run one after another, so a job's total is the SUM of its tools.
- Each tool is split across the job's cores (the reference FASTA is cut into
  one part per core), so a tool's time shrinks with cores, sublinearly.
- Each miRNA record (the wild type and every variant) is predicted
  separately, so time grows linearly with the number of sequences.
- A target filter (`targets`, or `restrict_to_pairs` for a network job) cuts
  the reference to a few records and every tool finishes in seconds, except
  TargetScan, which ignores the FASTA and always scans its own dataset.
- A network job runs the tools on both pools (TargetScan only on the gene
  pool), so its total covers both.

Where the numbers come from: every finished job records the elapsed seconds
per tool in its progress.json, with its cores, genome and pool. `History`
reads the newest finished jobs and keeps the median per-sequence,
per-reference-core time for each (genome, pool, filtered, tool), refreshed at
most every REFRESH_SECONDS. A combination with no history falls back to
DEFAULT_SECONDS, taken from the testers' genome-wide hg38 jobs on 3 cores.
"""

import json
import os
import time

# DEFAULT_SECONDS are per sequence at REF_CORES cores, genome-wide.
REF_CORES = 3
# Splitting the reference across cores helps, but not linearly (uneven
# chunks, per-process startup, I/O): t ~ cores**-CORE_EXPONENT.
CORE_EXPONENT = 0.8

DEFAULT_SECONDS = {
    "gene": {"RNAhybrid": 10800, "miRmap": 900, "PITA": 720, "miRanda": 600,
             "DMISO": 600, "Targetscan": 180},
    "lncrna": {"RNAhybrid": 9800, "miRmap": 800, "PITA": 600, "miRanda": 500,
               "DMISO": 500},
}
# With a target filter the reference is a handful of records. TargetScan is
# the exception: it scans its precomputed dataset whatever the filter says
# (and barely depends on cores either).
FILTERED_SECONDS = {"RNAhybrid": 20, "miRmap": 15, "PITA": 10, "miRanda": 5,
                    "DMISO": 15, "Targetscan": 180}
CORES_INSENSITIVE = ("Targetscan",)
LNCRNA_INCOMPATIBLE = ("Targetscan",)

WORKFLOW_POOLS = {
    "mir-target": ("gene",),
    "mir-lncrna": ("lncrna",),
    "mir-network": ("gene", "lncrna"),
}

REFRESH_SECONDS = 600
MAX_HISTORY_JOBS = 400
MIN_HISTORY_SAMPLES = 2


def core_scale(cores, tool):
    """Multiplier relative to REF_CORES for a tool run on `cores` cores."""
    if tool in CORES_INSENSITIVE:
        return 1.0
    cores = max(1, int(cores or REF_CORES))
    return (float(REF_CORES) / cores) ** CORE_EXPONENT


def default_seconds(pool, filtered, tool):
    if filtered:
        return FILTERED_SECONDS.get(tool)
    return DEFAULT_SECONDS.get(pool, {}).get(tool)


def _median(values):
    values = sorted(values)
    n = len(values)
    if not n:
        return None
    mid = n // 2
    if n % 2:
        return values[mid]
    return (values[mid - 1] + values[mid]) / 2.0


def _count_fasta_records(path):
    try:
        with open(path, "r") as fh:
            return sum(1 for line in fh if line.startswith(">"))
    except (IOError, OSError):
        return 0


class History(object):
    """Median per-sequence, per-REF_CORES seconds per (genome, pool, filtered,
    tool), from the newest finished jobs under jobs_dir. Never raises; a job
    that cannot be read is skipped."""

    def __init__(self, jobs_dir, refresh_seconds=REFRESH_SECONDS, max_jobs=MAX_HISTORY_JOBS):
        self.jobs_dir = jobs_dir
        self.refresh_seconds = refresh_seconds
        self.max_jobs = max_jobs
        self._samples = {}
        self._refreshed_at = None
        self.jobs_read = 0

    def refresh(self, force=False):
        now = time.time()
        if (not force and self._refreshed_at is not None
                and now - self._refreshed_at < self.refresh_seconds):
            return
        samples = {}
        jobs_read = 0
        try:
            entries = []
            for name in os.listdir(self.jobs_dir):
                meta_path = os.path.join(self.jobs_dir, name, "job.json")
                try:
                    entries.append((os.path.getmtime(meta_path), name))
                except OSError:
                    continue
            entries.sort(reverse=True)
        except OSError:
            entries = []
        for _mtime, name in entries[:self.max_jobs]:
            if self._add_job(os.path.join(self.jobs_dir, name), samples):
                jobs_read += 1
        self._samples = samples
        self.jobs_read = jobs_read
        self._refreshed_at = now

    def _add_job(self, job_dir, samples):
        try:
            with open(os.path.join(job_dir, "job.json"), "r") as fh:
                meta = json.load(fh)
        except (IOError, OSError, ValueError):
            return False
        if meta.get("status") != "succeeded":
            return False
        workflow = meta.get("workflow", "mir-target")
        pools = WORKFLOW_POOLS.get(workflow)
        if not pools:
            return False
        genome = meta.get("genome", "hg38")
        cores = meta.get("cores") or REF_CORES
        if workflow == "mir-network":
            filtered = bool(meta.get("restrict_to_pairs"))
        else:
            filtered = bool(meta.get("targets"))
        sequences = _count_fasta_records(os.path.join(job_dir, "mirna.fa")) or 1
        output_dir = meta.get("result_path") or os.path.join(job_dir, "output")
        added = False
        for pool in pools:
            progress_path = (os.path.join(output_dir, pool, "progress.json")
                             if workflow == "mir-network"
                             else os.path.join(output_dir, "progress.json"))
            try:
                with open(progress_path, "r") as fh:
                    status = json.load(fh).get("tools_status") or {}
            except (IOError, OSError, ValueError, AttributeError):
                continue
            for tool, info in status.items():
                if not isinstance(info, dict) or info.get("status") != "done":
                    continue
                elapsed = info.get("elapsed")
                if not isinstance(elapsed, (int, float)) or elapsed <= 0:
                    continue
                base = elapsed / (sequences * core_scale(cores, tool))
                samples.setdefault((genome, pool, filtered, tool), []).append(base)
                added = True
        return added

    def base_seconds(self, genome, pool, filtered, tool):
        """(median base seconds, sample count) or (None, 0) without enough history."""
        values = self._samples.get((genome, pool, filtered, tool), [])
        if len(values) < MIN_HISTORY_SAMPLES:
            return None, len(values)
        return _median(values), len(values)


_histories = {}


def history_for(jobs_dir):
    """One cached History per job directory (the app may point BASE_DIR at a
    temporary directory in tests)."""
    h = _histories.get(jobs_dir)
    if h is None:
        h = History(jobs_dir)
        _histories[jobs_dir] = h
    return h


def count_sequences(data):
    """Records the job will predict: the wild type plus its variants, summed
    over the job's miRNAs. Mirrors how the submit routes build mirna.fa: in a
    single-miRNA job the shift and modifications together make ONE variant; in
    a network job each `variants` spec is its own record and a `shifts` /
    `modifications` entry adds one more."""
    if data.get("workflow") == "mir-network":
        mirnas = data.get("mirna_ids") or []
        if not isinstance(mirnas, list):
            mirnas = []
        variants = data.get("variants") or {}
        shifts = data.get("shifts") or {}
        mods = data.get("modifications") or {}
        total = 0
        for m in dict.fromkeys(mirnas):
            n = 1
            specs = variants.get(m) if isinstance(variants, dict) else None
            if isinstance(specs, list):
                n += len(specs)
            if (isinstance(shifts, dict) and shifts.get(m)) or \
                    (isinstance(mods, dict) and mods.get(m)):
                n += 1
            total += n
        return max(1, total)
    n = 1
    if data.get("mirna_seq"):
        return 1
    if data.get("modifications") or data.get("shift"):
        n += 1
    return n


def estimate(workflow, genome, tools, cores, sequences, filtered, history=None):
    """Seconds per (pool, tool) and in total.

    Returns {workflow, genome, cores, sequences, filtered, tools: [{tool, pool,
    seconds, basis, history_jobs}], total_seconds, basis}. basis is "history"
    when every row came from finished jobs, "defaults" when none did, else
    "mixed". Tools unknown to the tables are skipped (0 s)."""
    pools = WORKFLOW_POOLS.get(workflow, ("gene",))
    if history is not None:
        history.refresh()
    rows = []
    for pool in pools:
        for tool in tools:
            if pool == "lncrna" and tool in LNCRNA_INCOMPATIBLE:
                continue
            base, n = (None, 0)
            if history is not None:
                base, n = history.base_seconds(genome, pool, filtered, tool)
            basis = "history"
            if base is None:
                base = default_seconds(pool, filtered, tool)
                basis = "defaults"
                if base is None:
                    continue
            seconds = base * max(1, sequences) * core_scale(cores, tool)
            rows.append({"tool": tool, "pool": pool,
                         "seconds": int(round(seconds)),
                         "basis": basis, "history_jobs": n})
    bases = set(r["basis"] for r in rows)
    if not bases:
        overall = "defaults"
    elif len(bases) == 1:
        overall = bases.pop()
    else:
        overall = "mixed"
    return {
        "workflow": workflow,
        "genome": genome,
        "cores": cores,
        "sequences": sequences,
        "filtered": bool(filtered),
        "tools": rows,
        "total_seconds": sum(r["seconds"] for r in rows),
        "basis": overall,
    }
