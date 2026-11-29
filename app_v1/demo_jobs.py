"""Demo jobs: one finished job per workflow that the site offers as an example.

The home page's "View demo results" menu lists them, so a visitor can see a
complete miR-Target, miR-LncRNA or miR-Network result before running anything.

Registry: ``<jobs_dir>/demo_jobs.json`` -> ``{"mir-target": "<job_id>", ...}``,
one succeeded job per workflow, maintained with this module's CLI (inside the
backend container, where the job directory is mounted):

    python3.6 -m app_v1.demo_jobs mark <job_id>       # register for its workflow
    python3.6 -m app_v1.demo_jobs unmark <workflow>   # or a job id
    python3.6 -m app_v1.demo_jobs list

The API serves the registry at GET /api/v1/jobs/demo, adds ``"demo": true`` to a
demo job's status, and refuses with HTTP 409 the requests that would change or
remove one: DELETE, kill, and the enrichment and verification POSTs. A demo job
is shared by every visitor, and enrichment and verification write into the job
directory, so one visitor's run would replace what everyone else sees. Run them
once, before marking the job, so the demo already shows them.

Job ids are server-specific, which is why the registry lives in the data
directory rather than in the frontend: a self-hosted site shows only the demo
jobs its own administrator marked, and none until then.
"""

import argparse
import json
import os
import sys

REGISTRY_FILENAME = "demo_jobs.json"
WORKFLOWS = ("mir-target", "mir-lncrna", "mir-network")

# job.json fields copied into the GET /api/v1/jobs/demo listing, enough for a
# menu entry and a short description; the job page loads the rest.
_SUMMARY_FIELDS = ("mirna_id", "mirna_ids", "genome", "tools", "pair_count",
                   "modifications", "shift", "finished_at")


def registry_path(jobs_dir):
    return os.path.join(jobs_dir, REGISTRY_FILENAME)


def load_registry(jobs_dir):
    """The registry as {workflow: job_id}; {} when absent or unreadable."""
    path = registry_path(jobs_dir)
    try:
        with open(path, "r") as fh:
            data = json.load(fh)
    except (IOError, OSError, ValueError):
        return {}
    if not isinstance(data, dict):
        return {}
    return dict((k, v) for k, v in data.items()
                if k in WORKFLOWS and isinstance(v, str) and v)


def save_registry(jobs_dir, registry):
    """Write the registry atomically (rename over the old file)."""
    path = registry_path(jobs_dir)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(registry, fh, indent=2, sort_keys=True)
        fh.write("\n")
    os.rename(tmp, path)


def _load_meta(jobs_dir, job_id):
    path = os.path.join(jobs_dir, job_id, "job.json")
    try:
        with open(path, "r") as fh:
            return json.load(fh)
    except (IOError, OSError, ValueError):
        return None


def is_demo_job(jobs_dir, job_id):
    """True when job_id is registered for any workflow."""
    return job_id in load_registry(jobs_dir).values()


def demo_jobs(jobs_dir):
    """The listing GET /api/v1/jobs/demo returns: one entry per registered
    workflow whose job still exists and succeeded, in WORKFLOWS order. A
    registered job that was removed or is not succeeded is left out, so the
    menu never points at a dead link."""
    registry = load_registry(jobs_dir)
    out = []
    for workflow in WORKFLOWS:
        job_id = registry.get(workflow)
        if not job_id:
            continue
        meta = _load_meta(jobs_dir, job_id)
        if not meta or meta.get("status") != "succeeded":
            continue
        entry = {"workflow": workflow, "job_id": job_id}
        for key in _SUMMARY_FIELDS:
            if meta.get(key) not in (None, "", [], {}):
                entry[key] = meta[key]
        out.append(entry)
    return out


def mark(jobs_dir, job_id):
    """Register job_id as the demo for its workflow, replacing any previous
    one. Returns (workflow, replaced_job_id_or_None). Raises ValueError when
    the job is missing, unfinished, or of an unknown workflow."""
    meta = _load_meta(jobs_dir, job_id)
    if meta is None:
        raise ValueError("job {} not found under {}".format(job_id, jobs_dir))
    if meta.get("status") != "succeeded":
        raise ValueError("job {} is {}, only a succeeded job can be a demo"
                         .format(job_id, meta.get("status")))
    workflow = meta.get("workflow")
    if workflow not in WORKFLOWS:
        raise ValueError("job {} has unknown workflow {!r}".format(job_id, workflow))
    registry = load_registry(jobs_dir)
    replaced = registry.get(workflow)
    registry[workflow] = job_id
    save_registry(jobs_dir, registry)
    return workflow, (replaced if replaced != job_id else None)


def unmark(jobs_dir, key):
    """Remove a registration by workflow name or job id. Returns the removed
    (workflow, job_id) or None when nothing matched."""
    registry = load_registry(jobs_dir)
    for workflow, job_id in list(registry.items()):
        if key in (workflow, job_id):
            del registry[workflow]
            save_registry(jobs_dir, registry)
            return workflow, job_id
    return None


def main(argv=None, out=None):
    out = out or sys.stdout
    parser = argparse.ArgumentParser(
        prog="python3.6 -m app_v1.demo_jobs",
        description="Register finished jobs as the site's demo results.")
    parser.add_argument("--jobs-dir",
                        default=os.environ.get("ISOTAR_JOB_DIR", "/opt/out/jobs"),
                        help="job directory (default: $ISOTAR_JOB_DIR or /opt/out/jobs)")
    sub = parser.add_subparsers(dest="command")
    sub.required = True
    p_mark = sub.add_parser("mark", help="register a succeeded job for its workflow")
    p_mark.add_argument("job_id")
    p_unmark = sub.add_parser("unmark", help="remove a registration")
    p_unmark.add_argument("key", help="workflow (mir-target, mir-lncrna, mir-network) or job id")
    sub.add_parser("list", help="show the registry and whether each job is served")
    args = parser.parse_args(argv)

    if not os.path.isdir(args.jobs_dir):
        print("error: jobs dir {} does not exist".format(args.jobs_dir), file=out)
        return 2

    if args.command == "mark":
        try:
            workflow, replaced = mark(args.jobs_dir, args.job_id)
        except ValueError as exc:
            print("error: {}".format(exc), file=out)
            return 1
        line = "marked {} as the {} demo".format(args.job_id, workflow)
        if replaced:
            line += " (replaces {})".format(replaced)
        print(line, file=out)
        return 0

    if args.command == "unmark":
        removed = unmark(args.jobs_dir, args.key)
        if not removed:
            print("nothing registered as {}".format(args.key), file=out)
            return 1
        print("unmarked {} ({})".format(removed[1], removed[0]), file=out)
        return 0

    registry = load_registry(args.jobs_dir)
    served = dict((e["workflow"], e) for e in demo_jobs(args.jobs_dir))
    if not registry:
        print("no demo jobs registered ({})".format(registry_path(args.jobs_dir)), file=out)
        return 0
    for workflow in WORKFLOWS:
        job_id = registry.get(workflow)
        if not job_id:
            print("{:<12} -".format(workflow), file=out)
            continue
        entry = served.get(workflow)
        if entry:
            what = entry.get("mirna_id") or ", ".join(entry.get("mirna_ids") or []) or ""
            print("{:<12} {}  served  {} {}".format(
                workflow, job_id, what, entry.get("genome", "")).rstrip(), file=out)
        else:
            print("{:<12} {}  NOT SERVED (job missing or not succeeded)".format(
                workflow, job_id), file=out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
