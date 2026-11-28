"""Ensembl ids and lncRNA gene labels in result databases (schema 3).

Run with:
    python3 -m unittest v2.tests.test_result_ensembl_ids
"""

import csv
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

from app_v1 import result_db  # noqa: E402
from app_v1.lncrna_reference import lncrna_gene_info  # noqa: E402

SEQ = "hsa-miR-21-5p,WT"
SEQ_ROWS = [{"sequence": SEQ, "base_id": "hsa-miR-21-5p", "header": SEQ, "label": "WT",
             "variant": "WT", "is_variant": 0, "seq": "UAGCUUAUCAGACUGAUGUUGA"}]
EDGES = {SEQ: {"NM_000314": {"miRanda", "PITA"}, "NM_001304718": {"miRanda"},
               "NM_999999": {"PITA"}}}
INFO = {
    "NM_000314": ("PTEN", "phosphatase and tensin homolog", "ENSG00000171862", "ENST00000371953.8"),
    "NM_001304718": ("PTEN", "phosphatase and tensin homolog", "ENSG00000171862", None),
}


class ResultDbEnsemblTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.db = os.path.join(self.tmp, "result.db")
        result_db.write_db(self.tmp, self.db, SEQ_ROWS, EDGES, INFO, csv_name="predictions.csv")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_rows_carry_ensembl_ids(self):
        genes = dict((g["gene_id"], g) for g in result_db.query_genes(self.db, number=10)["genes"])
        self.assertEqual((genes["NM_000314"]["ensembl_gene"], genes["NM_000314"]["ensembl_transcript"]),
                         ("ENSG00000171862", "ENST00000371953.8"))
        self.assertIsNone(genes["NM_001304718"]["ensembl_transcript"])
        self.assertIsNone(genes["NM_999999"]["ensembl_gene"])

    def test_keyword_matches_ensembl_and_target_ids(self):
        for kw, expected in (("ENST00000371953", ["NM_000314"]),
                             ("ensg00000171862", ["NM_000314", "NM_001304718"]),
                             ("NM_999999", ["NM_999999"])):
            res = result_db.query_genes(self.db, keyword=kw, number=10)
            self.assertEqual(sorted(g["gene_id"] for g in res["genes"]), expected, kw)
            self.assertEqual(res["total"], len(expected), kw)

    def test_label_sort_puts_unlabelled_targets_by_id(self):
        res = result_db.query_genes(self.db, sort_by="gene_label", order="asc", number=10)
        self.assertEqual([g["gene_id"] for g in res["genes"]], ["NM_999999", "NM_000314", "NM_001304718"])

    def test_csv_has_ensembl_columns(self):
        with open(os.path.join(self.tmp, "predictions.csv")) as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(list(rows[0].keys()),
                         ["sequence", "mirna", "variant", "gene_id", "gene_label", "gene_name",
                          "ensembl_gene", "ensembl_transcript", "tool"])
        row = [r for r in rows if r["gene_id"] == "NM_000314"][0]
        self.assertEqual(row["ensembl_transcript"], "ENST00000371953.8")

    def test_compare_rows_carry_ensembl_ids(self):
        res = result_db.compare_genes(self.db, SEQ, SEQ, keyword="ENST00000371953", number=10)
        self.assertEqual([(g["gene_id"], g["ensembl_gene"]) for g in res["genes"]],
                         [("NM_000314", "ENSG00000171862")])

    def test_schema_2_database_reads_with_null_ensembl_ids(self):
        c = sqlite3.connect(self.db)
        c.execute("CREATE TABLE gi2 AS SELECT gene_id, gene_label, gene_name FROM gene_info")
        c.execute("DROP TABLE gene_info")
        c.execute("ALTER TABLE gi2 RENAME TO gene_info")
        c.commit()
        c.close()
        res = result_db.query_genes(self.db, keyword="PTEN", number=10)
        self.assertEqual(res["total"], 2)
        self.assertIsNone(res["genes"][0]["ensembl_gene"])
        self.assertEqual(result_db.compare_genes(self.db, SEQ, SEQ, number=10)["total"], 3)


class LncrnaGeneInfoTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.db = os.path.join(self.tmp, "lnc.db")
        c = sqlite3.connect(self.db)
        c.execute("CREATE TABLE lncrna_reference (species TEXT, transcript_id TEXT, gene TEXT)")
        c.executemany("INSERT INTO lncrna_reference VALUES (?,?,?)", [
            ("hsa_hg38", "ENST00000534336", "ENSG00000251562"),
            ("hsa_hg38", "ENST00000761542", "ENSG00000299200"),
            ("mmu", "ENSMUST00000199504", "ENSMUSG00000104544")])
        c.execute("CREATE TABLE lncrna_gene (species TEXT, gene TEXT, symbol TEXT, description TEXT)")
        c.execute("INSERT INTO lncrna_gene VALUES ('hsa_hg38', 'ENSG00000251562', 'MALAT1', "
                  "'metastasis associated lung adenocarcinoma transcript 1')")
        c.commit()
        c.close()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_symbol_gene_and_missing(self):
        out = lncrna_gene_info(["ENST00000534336.5", "ENST00000761542", "ENST00000000000"],
                               "hg38", db_path=self.db)
        self.assertEqual(out["ENST00000534336.5"][:2], ("ENSG00000251562", "MALAT1"))
        self.assertEqual(out["ENST00000761542"], ("ENSG00000299200", None, None))
        self.assertEqual(out["ENST00000000000"], (None, None, None))

    def test_species_are_kept_apart(self):
        self.assertEqual(lncrna_gene_info(["ENSMUST00000199504"], "hg38", db_path=self.db)
                         ["ENSMUST00000199504"], (None, None, None))
        self.assertEqual(lncrna_gene_info(["ENSMUST00000199504"], "mmu", db_path=self.db)
                         ["ENSMUST00000199504"][0], "ENSMUSG00000104544")

    def test_database_without_lncrna_gene_table(self):
        c = sqlite3.connect(self.db)
        c.execute("DROP TABLE lncrna_gene")
        c.commit()
        c.close()
        out = lncrna_gene_info(["ENST00000534336"], "hg38", db_path=self.db)
        self.assertEqual(out["ENST00000534336"], ("ENSG00000251562", None, None))

    def test_committed_database_labels_known_lncrnas(self):
        out = lncrna_gene_info(["ENST00000534336"], "hg38")
        self.assertEqual(out["ENST00000534336"][:2], ("ENSG00000251562", "MALAT1"))
        out = lncrna_gene_info(["ENST00000429408"], "hg19")   # hg19 borrows hg38's symbols
        self.assertEqual(out["ENST00000429408"][1], "MAGI2-AS3")


if __name__ == "__main__":
    unittest.main()
