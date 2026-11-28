"""Gene targets given as Ensembl / FlyBase / WormBase ids (target_resolver).

Run with:
    python3 -m unittest v2.tests.test_target_resolver_ensembl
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

from app_v1.target_resolver import (  # noqa: E402
    canonical_ensembl_id, classify, resolve_targets, validate_gene_targets)

GENES = [  # species, raw_id, symbol
    ("hsa_hg38", "NM_000546", "TP53"), ("hsa_hg38", "NM_001126112", "TP53"),
    ("hsa_hg38", "XM_011523863", "BRCA1"),
    ("mmu", "NM_011640", "Trp53"),
    ("dme", "NM_057444", "Abl"),
    ("cel", "NM_001381281", "2L52.1"), ("cel", "NM_059121", "ain-2"),
]
LOOKUP = [  # species, ensembl_id, kind, raw_id
    ("hsa_hg38", "ENSG00000141510", "gene", "NM_000546"),
    ("hsa_hg38", "ENSG00000141510", "gene", "NM_001126112"),
    ("hsa_hg38", "ENST00000269305", "transcript", "NM_000546"),
    ("hsa_hg38", "ENSG00000012048", "gene", "XM_011523863"),
    ("mmu", "ENSMUSG00000059552", "gene", "NM_011640"),
    ("dme", "FBgn0000017", "gene", "NM_057444"),
    ("dme", "FBtr0070071", "transcript", "NM_057444"),
    ("cel", "WBGene00007063", "gene", "NM_001381281"),
    ("cel", "2L52.1a.1", "transcript", "NM_001381281"),
]


def make_db(path, schema=True):
    c = sqlite3.connect(path)
    c.execute("CREATE TABLE gene_mapping (species TEXT, raw_id TEXT, symbol TEXT, genename TEXT)")
    c.executemany("INSERT INTO gene_mapping VALUES (?,?,?,'')", GENES)
    if schema:
        c.execute("CREATE TABLE ensembl_lookup (species TEXT, ensembl_id TEXT, kind TEXT, raw_id TEXT)")
        c.executemany("INSERT INTO ensembl_lookup VALUES (?,?,?,?)", LOOKUP)
        c.execute("CREATE TABLE mapping_source (key TEXT PRIMARY KEY, value TEXT)")
        c.execute("INSERT INTO mapping_source VALUES ('schema', '2')")
    c.commit()
    c.close()


class ClassifyTest(unittest.TestCase):
    def test_shapes(self):
        cases = {"NM_000546.6": "accession", "XM_011523863": "accession",
                 "ENSG00000141510": "ensembl_gene", "ENSG00000141510.18": "ensembl_gene",
                 "ENSMUSG00000059552": "ensembl_gene", "FBgn0000017": "ensembl_gene",
                 "WBGene00007063": "ensembl_gene", "ensg00000141510": "ensembl_gene",
                 "ENST00000269305.9": "ensembl_transcript", "ENSDART00000000001": "ensembl_transcript",
                 "FBtr0070071": "ensembl_transcript",
                 "TP53": "symbol", "ENSA": "symbol", "2L52.1a.1": "symbol"}
        for token, kind in cases.items():
            self.assertEqual(classify(token), kind, token)

    def test_canonical_ids(self):
        self.assertEqual(canonical_ensembl_id("ensg00000141510.18"), "ENSG00000141510")
        self.assertEqual(canonical_ensembl_id("fbgn0000017"), "FBgn0000017")
        self.assertEqual(canonical_ensembl_id("FBTR0070071.2"), "FBtr0070071")
        self.assertEqual(canonical_ensembl_id("wbgene00007063"), "WBGene00007063")


class EnsemblTargetsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.db = os.path.join(self.tmp, "ref.db")
        make_db(self.db)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def validate(self, targets, genome="hg38"):
        out = validate_gene_targets(targets, genome, ref_db_path=self.db)
        return {r["target"]: r for r in out["results"]}, out

    def test_gene_id_selects_every_isoform(self):
        r, out = self.validate(["ENSG00000141510"])
        self.assertEqual(r["ENSG00000141510"]["matched_by"], "ensembl_gene")
        self.assertEqual(r["ENSG00000141510"]["refseq_count"], 2)
        self.assertEqual(r["ENSG00000141510"]["symbol"], "TP53")
        self.assertEqual(out["valid_count"], 1)

    def test_versioned_and_lowercase_gene_id(self):
        r, _ = self.validate(["ensg00000141510.18"])
        self.assertEqual(r["ensg00000141510.18"]["matched_by"], "ensembl_gene")

    def test_transcript_id_selects_its_twin_only(self):
        for t in ("ENST00000269305", "ENST00000269305.9"):
            r, _ = self.validate([t])
            self.assertEqual((r[t]["matched_by"], r[t]["refseq_count"], r[t]["symbol"]),
                             ("ensembl_transcript", 1, "TP53"), t)

    def test_transcript_without_twin_is_rejected_with_a_reason(self):
        r, out = self.validate(["ENST00000999999"])
        self.assertFalse(r["ENST00000999999"]["valid"])
        self.assertIn("no exact RefSeq equivalent", r["ENST00000999999"]["reason"])
        self.assertEqual(out["invalid"], ["ENST00000999999"])

    def test_species_are_kept_apart(self):
        r, _ = self.validate(["ENSMUSG00000059552"], "hg38")
        self.assertFalse(r["ENSMUSG00000059552"]["valid"])
        r, _ = self.validate(["ENSMUSG00000059552"], "mmu")
        self.assertEqual(r["ENSMUSG00000059552"]["symbol"], "Trp53")

    def test_fly_and_worm_ids(self):
        r, _ = self.validate(["FBgn0000017", "fbtr0070071"], "dme")
        self.assertEqual(r["FBgn0000017"]["matched_by"], "ensembl_gene")
        self.assertEqual(r["fbtr0070071"]["matched_by"], "ensembl_transcript")
        r, _ = self.validate(["WBGene00007063", "2L52.1a.1", "ain-2"], "cel")
        self.assertEqual(r["WBGene00007063"]["matched_by"], "ensembl_gene")
        self.assertEqual(r["2L52.1a.1"]["matched_by"], "ensembl_transcript")   # worm transcript name
        self.assertEqual(r["ain-2"]["matched_by"], "symbol")                     # symbol wins

    def test_symbols_and_accessions_still_work(self):
        r, _ = self.validate(["tp53", "NM_000546.6", "NM_999999"])
        self.assertEqual(r["tp53"]["matched_by"], "symbol")
        self.assertEqual(r["tp53"]["refseq_count"], 2)
        self.assertEqual(r["NM_000546.6"]["matched_by"], "accession")
        self.assertIn("not in this species", r["NM_999999"]["reason"])

    def test_resolve_targets_for_submission(self):
        details = []
        resolved, unresolved = resolve_targets(
            ["ENSG00000141510", "ENST00000269305", "BRCA1", "NM_777777", "ENST00000999999", "NOPE"],
            "hg38", ref_db_path=self.db, details=details)
        self.assertEqual(resolved, {"NM_000546", "NM_001126112", "XM_011523863", "NM_777777"})
        self.assertEqual(unresolved, ["ENST00000999999", "NOPE"])   # accession passes through unchecked
        by = {d["target"]: d for d in details}
        self.assertEqual(by["ENSG00000141510"]["refseq_count"], 2)
        self.assertEqual(by["BRCA1"]["matched_by"], "symbol")
        self.assertEqual(by["NOPE"]["reason"], "gene symbol not found for this species")

    def test_old_database_reports_ensembl_unsupported(self):
        old = os.path.join(self.tmp, "old.db")
        make_db(old, schema=False)
        out = validate_gene_targets(["ENSG00000141510", "TP53"], "hg38", ref_db_path=old)
        r = {x["target"]: x for x in out["results"]}
        self.assertIn("not supported", r["ENSG00000141510"]["reason"])
        self.assertEqual(r["TP53"]["matched_by"], "symbol")


if __name__ == "__main__":
    unittest.main()
