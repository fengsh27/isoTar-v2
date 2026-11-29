"""Tests for demo jobs: the registry CLI (app_v1/demo_jobs.py) and the API's
listing, status flag and read-only refusals.

The registry tests run against the standard library alone. The route tests
need Flask and Celery (skipped without them):
    python3 -m unittest v2.tests.test_demo_jobs
"""

import io
import json
import os
import shutil
import sys
import tempfile
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(os.path.dirname(_HERE))
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

from app_v1 import demo_jobs as dj  # noqa: E402

try:
    import flask  # noqa: F401
    import celery  # noqa: F401
    _HAS_WEB_DEPS = True
except ImportError:
    _HAS_WEB_DEPS = False


def _make_job(jobs_dir, job_id, workflow="mir-target", status="succeeded", **extra):
    job_dir = os.path.join(jobs_dir, job_id)
    out_dir = os.path.join(job_dir, "output")
    os.makedirs(out_dir)
    meta = {"job_id": job_id, "status": status, "workflow": workflow,
            "genome": "hg38", "tools": ["miRanda"], "result_path": out_dir}
    meta.update(extra)
    with open(os.path.join(job_dir, "job.json"), "w") as fh:
        json.dump(meta, fh)
    return meta


class RegistryTests(unittest.TestCase):
    def setUp(self):
        self.jobs = tempfile.mkdtemp(prefix="isotar-demo-")

    def tearDown(self):
        shutil.rmtree(self.jobs, ignore_errors=True)

    def _run(self, *argv):
        out = io.StringIO()
        rc = dj.main(["--jobs-dir", self.jobs] + list(argv), out=out)
        return rc, out.getvalue()

    def test_empty_registry(self):
        self.assertEqual(dj.load_registry(self.jobs), {})
        self.assertEqual(dj.demo_jobs(self.jobs), [])
        self.assertFalse(dj.is_demo_job(self.jobs, "nope"))
        rc, text = self._run("list")
        self.assertEqual(rc, 0)
        self.assertIn("no demo jobs registered", text)

    def test_mark_then_list_and_is_demo(self):
        _make_job(self.jobs, "t1", mirna_id="hsa-let-7a-5p", modifications=["4:C|U"])
        rc, text = self._run("mark", "t1")
        self.assertEqual(rc, 0)
        self.assertIn("marked t1 as the mir-target demo", text)
        self.assertTrue(dj.is_demo_job(self.jobs, "t1"))
        self.assertFalse(dj.is_demo_job(self.jobs, "t2"))
        listing = dj.demo_jobs(self.jobs)
        self.assertEqual(len(listing), 1)
        entry = listing[0]
        self.assertEqual(entry["workflow"], "mir-target")
        self.assertEqual(entry["job_id"], "t1")
        self.assertEqual(entry["mirna_id"], "hsa-let-7a-5p")
        self.assertEqual(entry["modifications"], ["4:C|U"])
        self.assertNotIn("result_path", entry)
        rc, text = self._run("list")
        self.assertEqual(rc, 0)
        self.assertIn("t1  served  hsa-let-7a-5p hg38", text)

    def test_mark_replaces_previous_for_the_workflow(self):
        _make_job(self.jobs, "t1")
        _make_job(self.jobs, "t2")
        self._run("mark", "t1")
        rc, text = self._run("mark", "t2")
        self.assertEqual(rc, 0)
        self.assertIn("(replaces t1)", text)
        self.assertEqual(dj.load_registry(self.jobs), {"mir-target": "t2"})
        self.assertFalse(dj.is_demo_job(self.jobs, "t1"))

    def test_mark_rejects_missing_unfinished_and_unknown_workflow(self):
        rc, text = self._run("mark", "ghost")
        self.assertEqual(rc, 1)
        self.assertIn("not found", text)
        _make_job(self.jobs, "running", status="running")
        rc, text = self._run("mark", "running")
        self.assertEqual(rc, 1)
        self.assertIn("is running", text)
        _make_job(self.jobs, "odd", workflow="mir-odd")
        rc, text = self._run("mark", "odd")
        self.assertEqual(rc, 1)
        self.assertIn("unknown workflow", text)
        self.assertEqual(dj.load_registry(self.jobs), {})

    def test_listing_orders_by_workflow_and_skips_dead_entries(self):
        _make_job(self.jobs, "n1", workflow="mir-network", mirna_ids=["hsa-miR-101-3p"],
                  pair_count=9)
        _make_job(self.jobs, "l1", workflow="mir-lncrna")
        _make_job(self.jobs, "t1")
        for job in ("n1", "l1", "t1"):
            self._run("mark", job)
        self.assertEqual([e["workflow"] for e in dj.demo_jobs(self.jobs)],
                         ["mir-target", "mir-lncrna", "mir-network"])
        # Job directory removed after registration: dropped from the listing,
        # still shown as NOT SERVED by the CLI, and no longer protected.
        shutil.rmtree(os.path.join(self.jobs, "l1"))
        self.assertEqual([e["workflow"] for e in dj.demo_jobs(self.jobs)],
                         ["mir-target", "mir-network"])
        rc, text = self._run("list")
        self.assertIn("l1  NOT SERVED", text)
        self.assertTrue(dj.is_demo_job(self.jobs, "l1"))

    def test_unmark_by_workflow_or_job_id(self):
        _make_job(self.jobs, "t1")
        _make_job(self.jobs, "l1", workflow="mir-lncrna")
        self._run("mark", "t1")
        self._run("mark", "l1")
        rc, text = self._run("unmark", "mir-target")
        self.assertEqual(rc, 0)
        self.assertIn("unmarked t1 (mir-target)", text)
        rc, text = self._run("unmark", "l1")
        self.assertEqual(rc, 0)
        self.assertEqual(dj.load_registry(self.jobs), {})
        rc, text = self._run("unmark", "l1")
        self.assertEqual(rc, 1)
        self.assertIn("nothing registered", text)

    def test_corrupt_registry_reads_as_empty(self):
        with open(dj.registry_path(self.jobs), "w") as fh:
            fh.write("{not json")
        self.assertEqual(dj.load_registry(self.jobs), {})
        with open(dj.registry_path(self.jobs), "w") as fh:
            json.dump({"mir-target": 5, "other": "x", "mir-lncrna": "l1"}, fh)
        self.assertEqual(dj.load_registry(self.jobs), {"mir-lncrna": "l1"})

    def test_missing_jobs_dir(self):
        out = io.StringIO()
        rc = dj.main(["--jobs-dir", os.path.join(self.jobs, "absent"), "list"], out=out)
        self.assertEqual(rc, 2)


class _FakeTask(object):
    def __init__(self):
        self.queued = []

    def apply_async(self, args=None, queue=None):
        self.queued.append((args, queue))
        return type("Result", (), {"id": "task-1"})()

    def delay(self, *args):
        self.queued.append((args, None))
        return type("Result", (), {"id": "task-1"})()


@unittest.skipUnless(_HAS_WEB_DEPS, "flask/celery not installed outside the image")
class DemoRouteTests(unittest.TestCase):
    def setUp(self):
        self.jobs = tempfile.mkdtemp(prefix="isotar-demo-api-")
        from app_v1 import app as appmod
        self.appmod = appmod
        self._saved_base = appmod.BASE_DIR
        self._saved_enrich = appmod.run_enrichment_task
        self._saved_verify = appmod.run_verification_task
        appmod.BASE_DIR = self.jobs
        appmod.run_enrichment_task = _FakeTask()
        appmod.run_verification_task = _FakeTask()
        appmod.app.config["TESTING"] = True
        self.client = appmod.app.test_client()
        _make_job(self.jobs, "demo-t", mirna_id="hsa-let-7a-5p")
        _make_job(self.jobs, "demo-n", workflow="mir-network", mirna_ids=["hsa-miR-101-3p"])
        _make_job(self.jobs, "own-t", mirna_id="hsa-miR-21-5p")
        dj.mark(self.jobs, "demo-t")
        dj.mark(self.jobs, "demo-n")

    def tearDown(self):
        self.appmod.BASE_DIR = self._saved_base
        self.appmod.run_enrichment_task = self._saved_enrich
        self.appmod.run_verification_task = self._saved_verify
        shutil.rmtree(self.jobs, ignore_errors=True)

    def test_listing_route(self):
        resp = self.client.get("/api/v1/jobs/demo")
        self.assertEqual(resp.status_code, 200)
        body = resp.get_json()
        self.assertEqual([e["workflow"] for e in body["demo_jobs"]],
                         ["mir-target", "mir-network"])
        self.assertEqual(body["demo_jobs"][0]["job_id"], "demo-t")
        self.assertEqual(body["demo_jobs"][0]["mirna_id"], "hsa-let-7a-5p")
        self.assertEqual(resp.headers.get("Cache-Control"), "no-store")

    def test_listing_route_empty_registry(self):
        os.remove(dj.registry_path(self.jobs))
        resp = self.client.get("/api/v1/jobs/demo")
        self.assertEqual(resp.status_code, 200)
        self.assertEqual(resp.get_json(), {"demo_jobs": []})

    def test_status_flags_demo_jobs_only(self):
        self.assertTrue(self.client.get("/api/v1/jobs/demo-t").get_json().get("demo"))
        self.assertNotIn("demo", self.client.get("/api/v1/jobs/own-t").get_json())

    def test_delete_refused_for_demo_and_allowed_otherwise(self):
        resp = self.client.delete("/api/v1/jobs/demo-t")
        self.assertEqual(resp.status_code, 409)
        body = resp.get_json()
        self.assertEqual(body["error"], "demo jobs are read-only")
        self.assertEqual(body["action"], "delete")
        self.assertTrue(os.path.exists(os.path.join(self.jobs, "demo-t", "job.json")))
        resp = self.client.delete("/api/v1/jobs/own-t")
        self.assertEqual(resp.status_code, 200)
        self.assertFalse(os.path.exists(os.path.join(self.jobs, "own-t")))

    def test_kill_refused_for_demo(self):
        resp = self.client.post("/api/v1/jobs/demo-t/kill")
        self.assertEqual(resp.status_code, 409)
        self.assertEqual(resp.get_json()["action"], "kill")

    def test_enrichment_post_refused_for_demo(self):
        resp = self.client.post("/api/v1/jobs/demo-t/enrichment", json={"organism": "Human"})
        self.assertEqual(resp.status_code, 409)
        self.assertEqual(resp.get_json()["action"], "enrichment")
        self.assertEqual(self.appmod.run_enrichment_task.queued, [])
        # A visitor's own job is unaffected.
        resp = self.client.post("/api/v1/jobs/own-t/enrichment", json={"organism": "Human"})
        self.assertNotEqual(resp.status_code, 409)

    def test_verification_post_refused_for_demo(self):
        resp = self.client.post("/api/v1/jobs/demo-n/verification", json={"tissue": "lung"})
        self.assertEqual(resp.status_code, 409)
        self.assertEqual(resp.get_json()["action"], "verification")
        self.assertEqual(self.appmod.run_verification_task.queued, [])

    def test_reads_still_work_on_demo_jobs(self):
        self.assertEqual(self.client.get("/api/v1/jobs/demo-t").status_code, 200)
        # Read routes answer as for any job (404 here: nothing was run yet),
        # never with the read-only refusal.
        for path in ("/api/v1/jobs/demo-n/verification", "/api/v1/jobs/demo-t/enrichment"):
            self.assertNotEqual(self.client.get(path).status_code, 409, path)


if __name__ == "__main__":
    unittest.main()
