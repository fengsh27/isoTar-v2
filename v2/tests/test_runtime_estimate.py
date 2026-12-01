"""Tests for the pre-submission runtime estimate (app_v1/runtime_estimate.py)
and POST /api/v1/jobs/estimate.

The model tests run against the standard library alone; the route tests need
Flask and Celery (skipped without them):
    python3 -m unittest v2.tests.test_runtime_estimate
"""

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

from app_v1 import runtime_estimate as re_  # noqa: E402

try:
    import flask  # noqa: F401
    import celery  # noqa: F401
    _HAS_WEB_DEPS = True
except ImportError:
    _HAS_WEB_DEPS = False


def _by_tool(out, pool="gene"):
    return dict((r["tool"], r) for r in out["tools"] if r["pool"] == pool)


class DefaultsModelTests(unittest.TestCase):
    def test_total_is_the_sum_of_tools_at_reference_cores(self):
        out = re_.estimate("mir-target", "hg38", ["RNAhybrid", "miRanda"], re_.REF_CORES, 1, False)
        rows = _by_tool(out)
        self.assertEqual(rows["RNAhybrid"]["seconds"], re_.DEFAULT_SECONDS["gene"]["RNAhybrid"])
        self.assertEqual(rows["miRanda"]["seconds"], re_.DEFAULT_SECONDS["gene"]["miRanda"])
        self.assertEqual(out["total_seconds"], 10800 + 600)
        self.assertEqual(out["basis"], "defaults")
        self.assertFalse(out["filtered"])

    def test_more_cores_shrink_sublinearly_except_targetscan(self):
        one = _by_tool(re_.estimate("mir-target", "hg38", ["RNAhybrid", "Targetscan"], 3, 1, False))
        six = _by_tool(re_.estimate("mir-target", "hg38", ["RNAhybrid", "Targetscan"], 6, 1, False))
        self.assertLess(six["RNAhybrid"]["seconds"], one["RNAhybrid"]["seconds"])
        self.assertGreater(six["RNAhybrid"]["seconds"], one["RNAhybrid"]["seconds"] / 2.0)
        self.assertEqual(six["Targetscan"]["seconds"], one["Targetscan"]["seconds"])

    def test_sequences_multiply(self):
        wt = re_.estimate("mir-target", "hg38", ["PITA"], 3, 1, False)["total_seconds"]
        var = re_.estimate("mir-target", "hg38", ["PITA"], 3, 2, False)["total_seconds"]
        self.assertEqual(var, 2 * wt)

    def test_filter_makes_it_seconds_but_not_for_targetscan(self):
        out = re_.estimate("mir-target", "hg38", ["RNAhybrid", "miRanda", "Targetscan"], 3, 1, True)
        rows = _by_tool(out)
        self.assertTrue(out["filtered"])
        self.assertLess(rows["RNAhybrid"]["seconds"] + rows["miRanda"]["seconds"], 60)
        self.assertEqual(rows["Targetscan"]["seconds"], re_.FILTERED_SECONDS["Targetscan"])

    def test_lncrna_pool_uses_its_table_and_drops_targetscan(self):
        out = re_.estimate("mir-lncrna", "hg38", ["RNAhybrid", "Targetscan"], 3, 1, False)
        self.assertEqual([r["tool"] for r in out["tools"]], ["RNAhybrid"])
        self.assertEqual(out["tools"][0]["pool"], "lncrna")
        self.assertEqual(out["total_seconds"], re_.DEFAULT_SECONDS["lncrna"]["RNAhybrid"])

    def test_network_covers_both_pools(self):
        out = re_.estimate("mir-network", "hg38", ["miRanda", "Targetscan"], 3, 1, False)
        pools = sorted((r["pool"], r["tool"]) for r in out["tools"])
        self.assertEqual(pools, [("gene", "Targetscan"), ("gene", "miRanda"), ("lncrna", "miRanda")])
        self.assertEqual(out["total_seconds"], 180 + 600 + 500)

    def test_unknown_tool_is_skipped(self):
        out = re_.estimate("mir-target", "hg38", ["NoSuchTool", "PITA"], 3, 1, False)
        self.assertEqual([r["tool"] for r in out["tools"]], ["PITA"])


class CountSequencesTests(unittest.TestCase):
    def test_single_mirna(self):
        self.assertEqual(re_.count_sequences({"workflow": "mir-target"}), 1)
        self.assertEqual(re_.count_sequences({"workflow": "mir-target", "modifications": ["4:C|U"]}), 2)
        self.assertEqual(re_.count_sequences({"workflow": "mir-lncrna", "shift": "-1|-1",
                                              "modifications": ["7:U|A"]}), 2)
        # A custom sequence has no variants.
        self.assertEqual(re_.count_sequences({"workflow": "mir-target", "mirna_seq": "ACGU" * 5,
                                              "modifications": ["4:C|U"]}), 1)

    def test_network(self):
        data = {"workflow": "mir-network", "mirna_ids": ["a", "b", "a"],
                "variants": {"a": [{"shift": "-1|0"}, {"modifications": ["8:A|U"]}]},
                "shifts": {"b": "0|1"}}
        # a: WT + 2 variants; b: WT + 1 (shifts entry); duplicate 'a' ignored.
        self.assertEqual(re_.count_sequences(data), 5)
        self.assertEqual(re_.count_sequences({"workflow": "mir-network", "mirna_ids": []}), 1)


def _write_job(jobs_dir, job_id, workflow, genome, cores, elapsed_by_tool, sequences=1,
               targets=None, restrict=False, status="succeeded"):
    job_dir = os.path.join(jobs_dir, job_id)
    out_dir = os.path.join(job_dir, "output")
    os.makedirs(out_dir)
    meta = {"job_id": job_id, "status": status, "workflow": workflow, "genome": genome,
            "cores": cores, "result_path": out_dir}
    if workflow == "mir-network":
        meta["restrict_to_pairs"] = restrict
    elif targets:
        meta["targets"] = targets
    with open(os.path.join(job_dir, "job.json"), "w") as fh:
        json.dump(meta, fh)
    with open(os.path.join(job_dir, "mirna.fa"), "w") as fh:
        for i in range(sequences):
            fh.write(">rec%d\nACGU\n" % i)
    pools = ("gene", "lncrna") if workflow == "mir-network" else (None,)
    for pool in pools:
        pdir = os.path.join(out_dir, pool) if pool else out_dir
        if pool:
            os.makedirs(pdir)
        status_map = dict((t, {"status": "done", "elapsed": e, "started_at": 1, "finished_at": 2})
                          for t, e in elapsed_by_tool.items()
                          if not (pool == "lncrna" and t == "Targetscan"))
        with open(os.path.join(pdir, "progress.json"), "w") as fh:
            json.dump({"tools_status": status_map}, fh)


class HistoryTests(unittest.TestCase):
    def setUp(self):
        self.jobs = tempfile.mkdtemp(prefix="isotar-est-")

    def tearDown(self):
        shutil.rmtree(self.jobs, ignore_errors=True)

    def test_history_overrides_defaults_once_two_samples_exist(self):
        h = re_.History(self.jobs)
        h.refresh(force=True)
        out = re_.estimate("mir-target", "hg38", ["miRanda"], 3, 1, False, history=h)
        self.assertEqual(out["basis"], "defaults")
        # Two genome-wide hg38 jobs on 3 cores where miRanda took 100 s and 200 s.
        _write_job(self.jobs, "j1", "mir-target", "hg38", 3, {"miRanda": 100})
        _write_job(self.jobs, "j2", "mir-target", "hg38", 3, {"miRanda": 200})
        h.refresh(force=True)
        out = re_.estimate("mir-target", "hg38", ["miRanda", "PITA"], 3, 1, False, history=h)
        rows = _by_tool(out)
        self.assertEqual(rows["miRanda"]["seconds"], 150)
        self.assertEqual(rows["miRanda"]["basis"], "history")
        self.assertEqual(rows["miRanda"]["history_jobs"], 2)
        self.assertEqual(rows["PITA"]["basis"], "defaults")   # no PITA history
        self.assertEqual(out["basis"], "mixed")

    def test_samples_are_normalised_by_sequences_and_cores(self):
        # 2 sequences on 6 cores took 100 s -> per sequence at 3 cores it is
        # 100 / (2 * core_scale(6)) ; estimating the same shape gives 100 back.
        _write_job(self.jobs, "j1", "mir-target", "hg38", 6, {"PITA": 100}, sequences=2)
        _write_job(self.jobs, "j2", "mir-target", "hg38", 6, {"PITA": 100}, sequences=2)
        h = re_.History(self.jobs)
        h.refresh(force=True)
        out = re_.estimate("mir-target", "hg38", ["PITA"], 6, 2, False, history=h)
        self.assertEqual(out["total_seconds"], 100)

    def test_filtered_genome_and_pool_are_separate_buckets(self):
        _write_job(self.jobs, "f1", "mir-target", "hg38", 3, {"PITA": 5}, targets=["TP53"])
        _write_job(self.jobs, "f2", "mir-target", "hg38", 3, {"PITA": 7}, targets=["TP53"])
        _write_job(self.jobs, "m1", "mir-target", "mmu", 3, {"PITA": 50})
        _write_job(self.jobs, "m2", "mir-target", "mmu", 3, {"PITA": 70})
        _write_job(self.jobs, "n1", "mir-network", "hg38", 3, {"PITA": 30}, restrict=False)
        _write_job(self.jobs, "n2", "mir-network", "hg38", 3, {"PITA": 40}, restrict=False)
        h = re_.History(self.jobs)
        h.refresh(force=True)
        self.assertEqual(re_.estimate("mir-target", "hg38", ["PITA"], 3, 1, True, history=h)["total_seconds"], 6)
        self.assertEqual(re_.estimate("mir-target", "mmu", ["PITA"], 3, 1, False, history=h)["total_seconds"], 60)
        # hg38 genome-wide gene PITA: the two network jobs' gene pools (30, 40).
        out = re_.estimate("mir-network", "hg38", ["PITA"], 3, 1, False, history=h)
        self.assertEqual([(r["pool"], r["seconds"]) for r in out["tools"]], [("gene", 35), ("lncrna", 35)])
        # Buckets are per pool, not per workflow: a single-miRNA gene job shares
        # the network jobs' gene-pool timings. An unrelated bucket stays on defaults.
        self.assertEqual(re_.estimate("mir-target", "hg38", ["PITA"], 3, 1, False, history=h)["total_seconds"], 35)
        self.assertEqual(re_.estimate("mir-target", "hg19", ["PITA"], 3, 1, False, history=h)["basis"], "defaults")

    def test_unfinished_and_broken_jobs_are_skipped(self):
        _write_job(self.jobs, "r1", "mir-target", "hg38", 3, {"PITA": 999}, status="running")
        os.makedirs(os.path.join(self.jobs, "broken"))
        with open(os.path.join(self.jobs, "broken", "job.json"), "w") as fh:
            fh.write("{nope")
        h = re_.History(self.jobs)
        h.refresh(force=True)
        self.assertEqual(h.jobs_read, 0)
        self.assertEqual(h.base_seconds("hg38", "gene", False, "PITA"), (None, 0))

    def test_refresh_is_rate_limited(self):
        h = re_.History(self.jobs, refresh_seconds=3600)
        h.refresh()
        _write_job(self.jobs, "j1", "mir-target", "hg38", 3, {"PITA": 10})
        _write_job(self.jobs, "j2", "mir-target", "hg38", 3, {"PITA": 10})
        h.refresh()                      # within the window: not re-read
        self.assertEqual(h.jobs_read, 0)
        h.refresh(force=True)
        self.assertEqual(h.jobs_read, 2)


@unittest.skipUnless(_HAS_WEB_DEPS, "flask/celery not installed outside the image")
class EstimateRouteTests(unittest.TestCase):
    def setUp(self):
        self.jobs = tempfile.mkdtemp(prefix="isotar-est-api-")
        from app_v1 import app as appmod
        self.appmod = appmod
        self._saved_base = appmod.BASE_DIR
        appmod.BASE_DIR = self.jobs
        appmod.app.config["TESTING"] = True
        self.client = appmod.app.test_client()

    def tearDown(self):
        self.appmod.BASE_DIR = self._saved_base
        shutil.rmtree(self.jobs, ignore_errors=True)

    def _post(self, body):
        return self.client.post("/api/v1/jobs/estimate", json=body)

    def test_single_job_estimate(self):
        resp = self._post({"workflow": "mir-target", "genome": "hg38", "cores": 3,
                           "tools": ["RNAhybrid", "Targetscan"], "modifications": ["4:C|U"]})
        self.assertEqual(resp.status_code, 200, resp.get_json())
        body = resp.get_json()
        self.assertEqual(body["sequences"], 2)
        self.assertFalse(body["filtered"])
        self.assertEqual(body["total_seconds"], 2 * (10800 + 180))
        self.assertEqual(resp.headers.get("Cache-Control"), "no-store")

    def test_targets_make_it_filtered(self):
        body = self._post({"workflow": "mir-lncrna", "genome": "hg38", "cores": 3,
                           "tools": ["RNAhybrid"], "targets": ["MALAT1"]}).get_json()
        self.assertTrue(body["filtered"])
        self.assertLess(body["total_seconds"], 60)
        body = self._post({"workflow": "mir-target", "cores": 3, "tools": ["PITA"],
                           "target_count": 3}).get_json()
        self.assertTrue(body["filtered"])

    def test_network_restrict_to_pairs_needs_pairs(self):
        base = {"workflow": "mir-network", "genome": "hg38", "cores": 3,
                "tools": ["miRanda"], "mirna_ids": ["hsa-miR-101-3p"]}
        wide = self._post(dict(base, restrict_to_pairs=True)).get_json()
        self.assertFalse(wide["filtered"])
        narrow = self._post(dict(base, restrict_to_pairs=True,
                                 pairs=[{"gene": "MCL1", "lncrna": "ENST1"}])).get_json()
        self.assertTrue(narrow["filtered"])
        self.assertEqual(sorted(r["pool"] for r in narrow["tools"]), ["gene", "lncrna"])

    def test_bad_input(self):
        self.assertEqual(self._post({"workflow": "nope", "tools": ["PITA"]}).status_code, 400)
        self.assertEqual(self._post({"workflow": "mir-target", "tools": []}).status_code, 400)
        self.assertEqual(self._post({"workflow": "mir-target", "tools": "PITA"}).status_code, 400)
        self.assertEqual(self._post({"workflow": "mir-target", "tools": ["PITA"],
                                     "cores": "lots"}).status_code, 400)


if __name__ == "__main__":
    unittest.main()
