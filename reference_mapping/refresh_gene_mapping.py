#!/usr/bin/env python3
"""Refresh gene_mapping in app_v1/reference_mapping.db from refseq_mapping/.

Replaces ONLY the gene_mapping table, from the per-reference files in
refseq_mapping/<ref>_RefSeq_mapping.tsv.gz (built by
refseq_mapping/build_refseq_mapping.py; sources in refseq_mapping/SOURCES.txt).
Every other table -- enst_refseq (TargetScan's ENST -> RefSeq map, which no
script here builds) and ensembl_mapping -- is copied through untouched and
checked afterwards. Do not use build_db.py for this: it deletes the database
and recreates only gene_mapping and ensembl_mapping, losing enst_refseq.

The new gene_mapping keeps the columns the app reads (species, raw_id, symbol,
genename) and adds the RefSeq version, NCBI Gene ID and Ensembl ids with how
they were matched. One row per (species, raw_id): the old table repeated a
RefSeq id once per genomic copy. It covers every protein-coding record (NM_ and
XM_) of each 3' UTR reference; the old one had NM_ only.

The work happens on a copy next to the database, which replaces it only after
the checks pass, so a failure leaves the original as it was.

    python3 reference_mapping/refresh_gene_mapping.py            # default paths
    python3 reference_mapping/refresh_gene_mapping.py --db other.db --dry-run
"""
import argparse
import csv
import glob
import gzip
import os
import shutil
import sqlite3
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DB = os.path.join(HERE, "..", "app_v1", "reference_mapping.db")
DEFAULT_MAPPING_DIR = os.path.join(HERE, "refseq_mapping")

# The NCBI Gene release the mapping files were built from (SOURCES.txt).
MAPPING_VERSION = "2026-11-26"

SCHEMA = """
CREATE TABLE gene_mapping (
    species            TEXT NOT NULL,  -- hsa_hg38, hsa_hg19, mmu, rno, cfa, mml, ptr, mdo, dre, dme, cel
    raw_id             TEXT NOT NULL,  -- unversioned RefSeq accession (NM_000546)
    refseq_version     TEXT,           -- the accession.version in the reference (NM_000546.6)
    symbol             TEXT,           -- NCBI's current gene symbol
    genename           TEXT,           -- NCBI's current gene description
    ncbi_gene_id       TEXT,
    ensembl_gene       TEXT,           -- '|'-joined when NCBI links several
    ensembl_transcript TEXT,           -- only when the record has an exact Ensembl twin
    match_level        TEXT,           -- transcript | gene_id | symbol | none
    UNIQUE (species, raw_id)
);
-- Symbol lookups compare case-insensitively ("symbol COLLATE NOCASE IN (...)"),
-- which only an index with the same collation can serve: without it each
-- lookup scanned the species' rows (~14 ms; 7 s for 500 targets, inside the
-- API's single worker). (species, raw_id) lookups use the UNIQUE index.
-- Indexes on the Ensembl columns are left for the feature that queries them:
-- they would add ~30 MB unused.
CREATE INDEX idx_gene_mapping_symbol ON gene_mapping (species, symbol COLLATE NOCASE);
CREATE TABLE IF NOT EXISTS mapping_source (key TEXT PRIMARY KEY, value TEXT);
"""


def species_code(filename):
    """hsa_hg38_RefSeq_mapping.tsv.gz -> hsa_hg38; mmu_mm10_... -> mmu."""
    ref = os.path.basename(filename).split("_RefSeq_mapping")[0]
    return ref if ref.startswith("hsa_") else ref.split("_")[0]


def read_rows(path):
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = row["refseq_id"]
            yield (species_code(path), acc.split(".")[0], acc,
                   row["gene_symbol"] or None, row["gene_description"] or None,
                   row["ncbi_gene_id"] or None, row["ensembl_gene"] or None,
                   row["ensembl_transcript"] or None, row["match_level"] or None)


def table_counts(conn):
    return {name: conn.execute('SELECT COUNT(*) FROM "{}"'.format(name)).fetchone()[0]
            for (name,) in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--db", default=DEFAULT_DB)
    ap.add_argument("--mapping-dir", default=DEFAULT_MAPPING_DIR)
    ap.add_argument("--dry-run", action="store_true", help="build and check the copy, keep the original")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.mapping_dir, "*_RefSeq_mapping.tsv.gz")))
    if not files:
        raise SystemExit("no *_RefSeq_mapping.tsv.gz in {}".format(args.mapping_dir))

    db = os.path.abspath(args.db)
    with sqlite3.connect(db) as conn:
        before = table_counts(conn)
        old_species = dict(conn.execute("SELECT species, COUNT(*) FROM gene_mapping GROUP BY species"))
    tmp = db + ".refresh.tmp"
    shutil.copyfile(db, tmp)
    try:
        conn = sqlite3.connect(tmp)
        conn.execute("DROP TABLE gene_mapping")
        conn.execute("DROP TABLE IF EXISTS mapping_source")
        conn.executescript(SCHEMA)
        per_file = {}
        for path in files:
            rows = list(read_rows(path))
            conn.executemany("INSERT INTO gene_mapping VALUES (?,?,?,?,?,?,?,?,?)", rows)
            per_file[os.path.basename(path)] = len(rows)
        source = {
            "version": MAPPING_VERSION,
            "built_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "builder": "reference_mapping/refresh_gene_mapping.py",
            "sources": "reference_mapping/refseq_mapping/SOURCES.txt",
        }
        source.update(("rows:" + k, str(v)) for k, v in per_file.items())
        conn.executemany("INSERT INTO mapping_source VALUES (?, ?)", sorted(source.items()))
        conn.commit()
        conn.execute("VACUUM")

        # Checks: the other tables are exactly as they were; gene_mapping is full.
        after = table_counts(conn)
        ok = conn.execute("PRAGMA integrity_check").fetchone()[0]
        if ok != "ok":
            raise SystemExit("integrity_check failed: {}".format(ok))
        for name, n in before.items():
            if name in ("gene_mapping", "mapping_source", "sqlite_sequence"):
                continue
            if after.get(name) != n:
                raise SystemExit("table {} changed: {} -> {} rows".format(name, n, after.get(name)))
        if after["gene_mapping"] != sum(per_file.values()):
            raise SystemExit("gene_mapping has {} rows, files {}".format(after["gene_mapping"], sum(per_file.values())))
        new_species = dict(conn.execute("SELECT species, COUNT(*) FROM gene_mapping GROUP BY species"))
        named = dict(conn.execute("SELECT species, SUM(symbol IS NOT NULL) FROM gene_mapping GROUP BY species"))
        conn.close()
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise

    print("%-9s %10s %10s %8s" % ("species", "old rows", "new rows", "named"))
    for sp in sorted(set(old_species) | set(new_species)):
        print("%-9s %10d %10d %7.1f%%" % (sp, old_species.get(sp, 0), new_species.get(sp, 0),
                                          100.0 * named.get(sp, 0) / max(1, new_species.get(sp, 0))))
    print("untouched tables:", ", ".join("%s=%d" % (k, v) for k, v in sorted(before.items())
                                         if k not in ("gene_mapping", "sqlite_sequence")))
    print("size: %.1f MB -> %.1f MB" % (os.path.getsize(db) / 1048576.0, os.path.getsize(tmp) / 1048576.0))
    if args.dry_run:
        os.remove(tmp)
        print("dry run: original kept")
    else:
        os.replace(tmp, db)
        print("replaced", db, "(mapping version %s)" % MAPPING_VERSION)


if __name__ == "__main__":
    main()
