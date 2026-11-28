"""TargetScan species checks: jobs that ran on human data, and enst_refseq rows
pointing at another organism's RefSeq.

Run with:
    python3 -m unittest v2.tests.test_targetscan_species_checks
"""

import gzip
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(os.path.dirname(_HERE))
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

from app_v1.targetscan_check import ran_on_human_data, targetscan_warnings  # noqa: E402

CLEAN = os.path.join(_REPO, "reference_mapping", "clean_enst_refseq.py")


def write_targetscan(output_dir, first_ids):
    d = os.path.join(output_dir, "Targetscan")
    os.makedirs(d)
    with open(os.path.join(d, "mir_WT_part_0_out1.sort.txt"), "w") as f:
        f.write("a_Gene_ID\tmiRNA_family_ID\tspecies_ID\n")
        for i in first_ids:
            f.write("%s\tfam\t7227\n" % i)


class TargetscanWarningsTest(unittest.TestCase):
    def setUp(self):
        self.out = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.out)

    def test_fly_job_on_human_data_is_flagged(self):
        write_targetscan(self.out, ["ENST00000000233.5", "ENST00000000412.3"])
        self.assertTrue(ran_on_human_data(self.out))
        w = targetscan_warnings({"genome": "dme", "tools": ["miRanda", "Targetscan"]}, self.out)
        self.assertEqual([x["code"] for x in w], ["targetscan_wrong_species"])
        self.assertIn("fly", w[0]["message"])
        self.assertNotIn("no fly release", w[0]["message"])

    def test_dog_job_mentions_there_is_no_release(self):
        write_targetscan(self.out, ["ENST00000000233.5"])
        w = targetscan_warnings({"genome": "cfa", "tools": ["Targetscan"]}, self.out)
        self.assertIn("no dog release", w[0]["message"])

    def test_species_own_ids_are_not_flagged(self):
        for ids in (["FBtr0070071"], ["ENSMUST00000000001.4"], ["ENSDARG00000000001"], ["171687.1"]):
            out = tempfile.mkdtemp()
            try:
                write_targetscan(out, ids)
                self.assertEqual(targetscan_warnings({"genome": "dme", "tools": ["Targetscan"]}, out), [], ids)
            finally:
                shutil.rmtree(out)

    def test_human_jobs_and_jobs_without_targetscan(self):
        write_targetscan(self.out, ["ENST00000000233.5"])
        self.assertEqual(targetscan_warnings({"genome": "hg38", "tools": ["Targetscan"]}, self.out), [])
        self.assertEqual(targetscan_warnings({"genome": "dme", "tools": ["miRanda"]}, self.out), [])
        self.assertEqual(targetscan_warnings({"genome": "dme", "tools": ["Targetscan"]}, None), [])

    def test_network_pool_layout(self):
        write_targetscan(os.path.join(self.out, "gene"), ["ENST00000000233.5"])
        self.assertTrue(ran_on_human_data(self.out))


class CleanEnstRefseqTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.db = os.path.join(self.tmp, "m.db")
        c = sqlite3.connect(self.db)
        c.executescript("""
            CREATE TABLE enst_refseq (build TEXT NOT NULL, enst TEXT NOT NULL, refseq TEXT NOT NULL);
            INSERT INTO enst_refseq VALUES
              ('Release6', 'FBtr0070161', 'NM_153406'),     -- mouse accession: removed
              ('Release6', 'FBtr0070071', 'NM_057444'),     -- fly, listed by NCBI: kept
              ('Release6', 'FBtr0099999', 'NM_999999'),     -- listed nowhere: kept
              ('Release6', 'FBtr0055555', 'NM_555555'),     -- only the mouse annotation lists it: removed
              ('Release6', 'FBtr0066666', 'NM_666666'),     -- the fly annotation lists it: kept
              ('GRCm38', 'ENSMUST00000218766', 'NM_153406'); -- mouse in the mouse block: kept
            CREATE TABLE gene_mapping (species TEXT, raw_id TEXT);
            INSERT INTO gene_mapping VALUES ('mmu', 'NM_555555'), ('dme', 'NM_666666'), ('mmu', 'NM_666666');
        """)
        c.commit()
        c.close()
        self.g2e = os.path.join(self.tmp, "gene2ensembl.gz")
        with gzip.open(self.g2e, "wt") as f:
            f.write("#tax_id\tGeneID\tEnsembl_gene_identifier\tRNA_nucleotide_accession.version\tEnsembl_rna_identifier\n")
            f.write("10090\t74392\tENSMUSG00000033444\tNM_153406.3\tENSMUST00000218766.3\n")
            f.write("7227\t30980\tFBgn0004034\tNM_057444.3\tFBtr0070071\n")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_clean(self, *extra):
        return subprocess.run([sys.executable, CLEAN, "--db", self.db, "--gene2ensembl", self.g2e] + list(extra),
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)

    def test_removes_only_cross_organism_rows(self):
        proc = self.run_clean()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        c = sqlite3.connect(self.db)
        self.assertEqual(sorted(c.execute("SELECT build, enst FROM enst_refseq").fetchall()), [
            ("GRCm38", "ENSMUST00000218766"), ("Release6", "FBtr0066666"),
            ("Release6", "FBtr0070071"), ("Release6", "FBtr0099999")])
        note = c.execute("SELECT value FROM mapping_source WHERE key='enst_refseq_cleaned'").fetchone()[0]
        self.assertIn("Release6->taxon 10090: 2", note)

    def test_dry_run_keeps_the_original(self):
        self.assertEqual(self.run_clean("--dry-run").returncode, 0)
        self.assertEqual(sqlite3.connect(self.db).execute("SELECT COUNT(*) FROM enst_refseq").fetchone()[0], 6)


if __name__ == "__main__":
    unittest.main()
