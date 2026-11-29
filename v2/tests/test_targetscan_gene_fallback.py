"""TargetScan transcripts without a RefSeq twin resolve through their gene.

Run with:
    python3 -m unittest v2.tests.test_targetscan_gene_fallback
"""

import os
import shutil
import sqlite3
import sys
import tempfile
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(os.path.dirname(_HERE))
if _REPO not in sys.path:
    sys.path.insert(0, _REPO)

from app_v1 import network_results, result_db  # noqa: E402
from app_v1.parse_result import build_enst_to_refseq_map, parseTargetScanResults  # noqa: E402

_SHIPPED_DB = os.path.join(_REPO, "app_v1", "reference_mapping.db")

ENST_REFSEQ = [  # build, enst, refseq
    ("GRCh38", "ENST00000320356.7", "NM_004456"),     # EZH2 twin, not scanned by TargetScan
    ("GRCh38", "ENST00000460911", "NM_001203247"),   # EZH2 twin, not scanned
    ("GRCh38", "ENST00000369026", "NM_021960"),      # MCL1 twin, scanned
    ("GRCh38", "ENST00000307940", "NM_182763"),      # MCL1 twin, scanned
    ("GRCm38", "ENSMUST00000000001", "NM_010305"),
]
LOOKUP = [  # species, ensembl_id (gene), raw_id
    ("hsa_hg38", "ENSG00000106462", "NM_004456"), ("hsa_hg38", "ENSG00000106462", "NM_001203247"),
    ("hsa_hg38", "ENSG00000143384", "NM_021960"), ("hsa_hg38", "ENSG00000143384", "NM_182763"),
    ("hsa_hg38", "ENSG00000143384", "NM_001197320"),
    ("mmu", "ENSMUSG00000000001", "NM_010305"),
]
SCANNED = [  # build, transcript, gene
    ("GRCh38", "ENST00000478654", "ENSG00000106462"),   # EZH2 representative, no twin
    ("GRCh38", "ENST00000369026", "ENSG00000143384"),
    ("GRCh38", "ENST00000307940", "ENSG00000143384"),
    ("GRCh38", "ENST00000999999", "ENSG00000143384"),   # MCL1 extra model, no twin
    ("GRCh38", "ENST00000888888", "ENSG00000000000"),   # gene with no RefSeq at all
]


def make_db(path, with_table=True):
    c = sqlite3.connect(path)
    c.execute("CREATE TABLE enst_refseq (build TEXT, enst TEXT, refseq TEXT)")
    c.executemany("INSERT INTO enst_refseq VALUES (?,?,?)", ENST_REFSEQ)
    c.execute("CREATE TABLE ensembl_lookup (species TEXT, ensembl_id TEXT, kind TEXT, raw_id TEXT)")
    c.executemany("INSERT INTO ensembl_lookup VALUES (?,?,'gene',?)", LOOKUP)
    if with_table:
        c.execute("CREATE TABLE targetscan_transcript (build TEXT, transcript TEXT, gene TEXT)")
        c.executemany("INSERT INTO targetscan_transcript VALUES (?,?,?)", SCANNED)
    c.commit()
    c.close()


def ts_row(transcript, site="8mer", species="9606"):
    return "\t".join([transcript, "miR-101-3p", species, "1", "8", "1", "8", "1", site,
                      "x", site, species, "", "0"])


class GeneFallbackTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.db = os.path.join(self.tmp, "ref.db")
        make_db(self.db)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_twinless_transcript_maps_to_its_genes_refseq_records(self):
        mp = build_enst_to_refseq_map(self.db, genome="hg38")
        self.assertEqual(mp["ENST00000478654"], {"NM_004456", "NM_001203247"})

    def test_twins_stay_exact(self):
        mp = build_enst_to_refseq_map(self.db, genome="hg38")
        self.assertEqual(mp["ENST00000369026"], {"NM_021960"})
        self.assertEqual(mp["ENST00000320356"], {"NM_004456"})

    def test_fallback_skips_records_targetscan_judged_through_a_twin(self):
        # MCL1's extra model may only speak for NM_001197320: NM_021960 and
        # NM_182763 have twins TargetScan scanned itself.
        mp = build_enst_to_refseq_map(self.db, genome="hg38")
        self.assertEqual(mp["ENST00000999999"], {"NM_001197320"})

    def test_gene_without_refseq_stays_unmapped(self):
        self.assertNotIn("ENST00000888888", build_enst_to_refseq_map(self.db, genome="hg38"))

    def test_other_builds_are_untouched(self):
        mp = build_enst_to_refseq_map(self.db, genome="mmu")
        self.assertEqual(mp, {"ENSMUST00000000001": {"NM_010305"}})

    def test_database_without_the_table_keeps_twins_only(self):
        old = os.path.join(self.tmp, "old.db")
        make_db(old, with_table=False)
        mp = build_enst_to_refseq_map(old, genome="hg38")
        self.assertNotIn("ENST00000478654", mp)
        self.assertEqual(mp["ENST00000369026"], {"NM_021960"})

    def test_parsed_hit_reaches_the_target_list(self):
        out = os.path.join(self.tmp, "ts.txt")
        with open(out, "w") as fh:
            fh.write("header\n" + ts_row("ENST00000478654.1") + "\n")
        mp = build_enst_to_refseq_map(self.db, genome="hg38")
        res = parseTargetScanResults(out, {}, enst_to_refseq=mp, targets={"NM_004456", "NM_021960"})
        self.assertEqual(res["prediction"]["TargetScan"], ["NM_004456"])


class CacheVersionTest(unittest.TestCase):
    def test_network_db_older_than_schema_is_rebuilt(self):
        tmp = tempfile.mkdtemp()
        try:
            stale = os.path.join(tmp, network_results.NETWORK_DB_FILENAME)
            sqlite3.connect(stale).close()        # user_version 0
            calls = []
            orig = network_results._build_network_db
            network_results._build_network_db = lambda o, p: calls.append(p)
            try:
                network_results.ensure_network_db(tmp)
            finally:
                network_results._build_network_db = orig
            self.assertEqual(calls, [stale])
            self.assertGreaterEqual(result_db.SCHEMA_VERSION, 4)
        finally:
            shutil.rmtree(tmp)


@unittest.skipUnless(os.path.getsize(_SHIPPED_DB) > 1 << 20 if os.path.exists(_SHIPPED_DB) else False,
                     "reference_mapping.db is a Git LFS pointer")
class ShippedDatabaseTest(unittest.TestCase):
    def test_ezh2_representative_transcript_resolves(self):
        mp = build_enst_to_refseq_map(_SHIPPED_DB, genome="hg38")
        self.assertEqual(mp["ENST00000478654"],
                         {"NM_004456", "NM_001203247", "NM_001203248", "NM_001203249", "NM_152998"})
        mp = build_enst_to_refseq_map(_SHIPPED_DB, genome="hg19")
        self.assertIn("NM_004456", mp["ENST00000478654"])


if __name__ == "__main__":
    unittest.main()
