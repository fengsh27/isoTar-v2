"""reference_mapping/refresh_gene_mapping.py and the gene-name lookups it serves.

Run with:
    python3 -m unittest v2.tests.test_gene_mapping_refresh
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

from app_v1 import result_db  # noqa: E402

REFRESH = os.path.join(_REPO, "reference_mapping", "refresh_gene_mapping.py")
HEADER = "refseq_id\tgene_symbol\tgene_description\tncbi_gene_id\tensembl_gene\tensembl_transcript\tmatch_level\n"


def write_gz(path, rows):
    with gzip.open(path, "wt") as f:
        f.write(HEADER)
        for r in rows:
            f.write("\t".join(r) + "\n")


class RefreshScriptTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.db = os.path.join(self.tmp, "reference_mapping.db")
        c = sqlite3.connect(self.db)
        c.executescript("""
            CREATE TABLE gene_mapping (id INTEGER PRIMARY KEY AUTOINCREMENT, species TEXT NOT NULL,
                                       raw_id TEXT NOT NULL, symbol TEXT, genename TEXT);
            INSERT INTO gene_mapping (species, raw_id, symbol, genename) VALUES
                ('hsa_hg38', 'NM_000546', 'TP53', 'old name'), ('hsa_hg38', 'NM_000546', 'TP53', 'old name');
            CREATE TABLE enst_refseq (build TEXT NOT NULL, enst TEXT NOT NULL, refseq TEXT NOT NULL);
            INSERT INTO enst_refseq VALUES ('GRCh38', 'ENST00000269305', 'NM_000546');
            CREATE TABLE ensembl_mapping (ensembl_id TEXT, symbol TEXT);
            INSERT INTO ensembl_mapping VALUES ('ENST00000269305', 'TP53');
        """)
        c.commit()
        c.close()
        self.maps = os.path.join(self.tmp, "refseq_mapping")
        os.mkdir(self.maps)
        write_gz(os.path.join(self.maps, "hsa_hg38_RefSeq_mapping.tsv.gz"), [
            ("NM_000546.6", "TP53", "tumor protein p53", "7157", "ENSG00000141510", "ENST00000269305.9", "transcript"),
            ("XM_011523863.3", "BRCA1", "BRCA1 DNA repair associated", "672", "ENSG00000012048", "", "gene_id")])
        write_gz(os.path.join(self.maps, "cfa_canFam3_RefSeq_mapping.tsv.gz"), [
            ("XM_005624312.2", "BRCA1", "BRCA1 DNA repair associated", "403437", "ENSCAFG00000014600", "", "gene_id")])

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def refresh(self, *extra):
        return subprocess.run([sys.executable, REFRESH, "--db", self.db, "--mapping-dir", self.maps] + list(extra),
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)

    def test_replaces_only_gene_mapping(self):
        proc = self.refresh()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        c = sqlite3.connect(self.db)
        self.assertEqual(c.execute("SELECT * FROM enst_refseq").fetchall(),
                         [("GRCh38", "ENST00000269305", "NM_000546")])
        self.assertEqual(c.execute("SELECT COUNT(*) FROM ensembl_mapping").fetchone()[0], 1)
        rows = c.execute("SELECT species, raw_id, refseq_version, symbol, genename, match_level "
                         "FROM gene_mapping ORDER BY species, raw_id").fetchall()
        self.assertEqual(rows, [
            ("cfa", "XM_005624312", "XM_005624312.2", "BRCA1", "BRCA1 DNA repair associated", "gene_id"),
            ("hsa_hg38", "NM_000546", "NM_000546.6", "TP53", "tumor protein p53", "transcript"),
            ("hsa_hg38", "XM_011523863", "XM_011523863.3", "BRCA1", "BRCA1 DNA repair associated", "gene_id")])
        self.assertEqual(c.execute("SELECT value FROM mapping_source WHERE key='version'").fetchone()[0],
                         "2026-11-26")
        plan = c.execute("EXPLAIN QUERY PLAN SELECT raw_id FROM gene_mapping WHERE species='hsa_hg38' "
                         "AND symbol COLLATE NOCASE IN ('tp53')").fetchall()[-1][-1]
        self.assertIn("idx_gene_mapping_symbol", plan)

    def test_dry_run_keeps_the_original(self):
        proc = self.refresh("--dry-run")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        c = sqlite3.connect(self.db)
        self.assertEqual(c.execute("SELECT COUNT(*) FROM gene_mapping").fetchone()[0], 2)  # old duplicated rows
        self.assertFalse(os.path.exists(self.db + ".refresh.tmp"))

    def test_lookups_on_the_refreshed_table(self):
        self.assertEqual(self.refresh().returncode, 0)
        saved = result_db.REFERENCE_MAPPING_DB
        result_db.REFERENCE_MAPPING_DB = self.db
        try:
            self.assertEqual(result_db._load_gene_info(["NM_000546", "XM_005624312"], "hg38"),
                             {"NM_000546": ("TP53", "tumor protein p53")})   # dog id is not an hg38 row
            self.assertEqual(result_db._load_gene_info(["XM_005624312"], "cfa"),
                             {"XM_005624312": ("BRCA1", "BRCA1 DNA repair associated")})
            self.assertIn("XM_005624312", result_db._load_gene_info(["XM_005624312"]))  # no genome: any row
            self.assertEqual(result_db.reference_mapping_version(), "2026-11-26")
        finally:
            result_db.REFERENCE_MAPPING_DB = saved


class LoadGeneInfoTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.db = os.path.join(self.tmp, "m.db")
        c = sqlite3.connect(self.db)
        c.execute("CREATE TABLE gene_mapping (species TEXT, raw_id TEXT, symbol TEXT, genename TEXT)")
        c.executemany("INSERT INTO gene_mapping VALUES ('mmu', ?, ?, '')",
                      [("NM_%06d" % i, "G%d" % i) for i in range(2000)])
        c.commit()
        c.close()
        self.saved = result_db.REFERENCE_MAPPING_DB
        result_db.REFERENCE_MAPPING_DB = self.db

    def tearDown(self):
        result_db.REFERENCE_MAPPING_DB = self.saved
        shutil.rmtree(self.tmp)

    def test_batches_past_the_sqlite_variable_limit(self):
        ids = ["NM_%06d" % i for i in range(2000)]
        info = result_db._load_gene_info(ids, "mmu")
        self.assertEqual(len(info), 2000)
        self.assertEqual(info["NM_001999"], ("G1999", ""))

    def test_old_database_has_no_version(self):
        self.assertIsNone(result_db.reference_mapping_version())

    def test_empty_input(self):
        self.assertEqual(result_db._load_gene_info([], "mmu"), {})


if __name__ == "__main__":
    unittest.main()
