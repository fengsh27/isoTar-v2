#!/usr/bin/env python3
"""Remove enst_refseq rows that map a transcript to another organism's RefSeq.

enst_refseq (TargetScan's Ensembl/FlyBase transcript -> RefSeq map, one block
per assembly) has no builder in this repo. Its fly block (Release6) was built
from Ensembl's fly RefSeq cross-references, which link some FlyBase transcripts
to MOUSE accessions -- e.g. FBtr0070161 -> NM_153406, which NCBI (and UCSC's
mm10/dm6 annotation) assign to mouse Specc1l. Every fly TargetScan hit on such
a transcript was reported as a mouse gene.

An accession's organism comes from two sources: NCBI's gene2ensembl (NCBI
issues RefSeq accessions) and gene_mapping in this database, i.e. the UCSC
annotation of the assembly each 3' UTR reference was built from. A row is
removed only when one of them places its RefSeq in a DIFFERENT organism and
neither places it in the row's own; accessions neither source lists are kept
(fly and worm are barely covered by gene2ensembl, which is no evidence of an
error). Run after refresh_gene_mapping.py so gene_mapping is current.

Works on a copy next to the database and replaces it only after the checks
pass; records what it did in mapping_source.

    python3 reference_mapping/clean_enst_refseq.py --gene2ensembl gene2ensembl.gz [--dry-run]
"""
import argparse
import collections
import gzip
import os
import shutil
import sqlite3
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DB = os.path.join(HERE, "..", "app_v1", "reference_mapping.db")
BUILD_TAXON = {"GRCh38": "9606", "GRCh37": "9606", "GRCm38": "10090",
               "Release6": "7227", "GRCz11": "7955", "WBcel235": "6239"}
# gene_mapping species code -> NCBI taxon
SPECIES_TAXON = {"hsa_hg38": "9606", "hsa_hg19": "9606", "mmu": "10090", "rno": "10116",
                 "cfa": "9615", "mml": "9544", "ptr": "9598", "mdo": "13616",
                 "dre": "7955", "dme": "7227", "cel": "6239"}


def nov(acc):
    return acc.split(".")[0]


def ncbi_taxa(gene2ensembl, accessions):
    """accession (unversioned) -> set of NCBI taxa listing it, for `accessions` only."""
    taxa = collections.defaultdict(set)
    with gzip.open(gene2ensembl, "rt") as f:
        for line in f:
            p = line.split("\t", 4)
            if len(p) > 3:
                acc = nov(p[3])
                if acc in accessions:
                    taxa[acc].add(p[0])
    return taxa


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--db", default=DEFAULT_DB)
    ap.add_argument("--gene2ensembl", required=True,
                    help="NCBI https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2ensembl.gz")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    db = os.path.abspath(args.db)
    tmp = db + ".clean.tmp"
    shutil.copyfile(db, tmp)
    try:
        conn = sqlite3.connect(tmp)
        rows = conn.execute("SELECT rowid, build, enst, refseq FROM enst_refseq").fetchall()
        taxa = ncbi_taxa(args.gene2ensembl, {nov(r[3]) for r in rows})
        has_mapping = conn.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='gene_mapping'").fetchone()
        if has_mapping:
            for species, raw_id in conn.execute("SELECT species, raw_id FROM gene_mapping"):
                if species in SPECIES_TAXON:
                    taxa[nov(raw_id)].add(SPECIES_TAXON[species])
        bad, per_build = [], collections.Counter()
        for rowid, build, enst, refseq in rows:
            want = BUILD_TAXON.get(build)
            seen = taxa.get(nov(refseq))
            if want and seen and want not in seen:
                bad.append(rowid)
                per_build[(build, ",".join(sorted(seen)))] += 1
        conn.executemany("DELETE FROM enst_refseq WHERE rowid = ?", [(r,) for r in bad])
        conn.execute("CREATE TABLE IF NOT EXISTS mapping_source (key TEXT PRIMARY KEY, value TEXT)")
        conn.execute("INSERT OR REPLACE INTO mapping_source VALUES (?, ?)",
                     ("enst_refseq_cleaned", "%s: removed %d rows whose RefSeq NCBI or gene_mapping assigns "
                      "to another organism (%s) -- reference_mapping/clean_enst_refseq.py" % (
                          time.strftime("%Y-%m-%d"), len(bad),
                          "; ".join("%s->taxon %s: %d" % (b, t, n) for (b, t), n in sorted(per_build.items())))))
        conn.commit()
        conn.execute("VACUUM")
        left = conn.execute("SELECT COUNT(*) FROM enst_refseq").fetchone()[0]
        ok = conn.execute("PRAGMA integrity_check").fetchone()[0]
        conn.close()
        if ok != "ok" or left != len(rows) - len(bad):
            raise SystemExit("check failed: integrity=%s rows=%d expected=%d" % (ok, left, len(rows) - len(bad)))
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise

    for (build, t), n in sorted(per_build.items()):
        print("%-9s rows mapped to taxon %s RefSeq: %d removed" % (build, t, n))
    print("enst_refseq: %d -> %d rows" % (len(rows), left))
    if args.dry_run:
        os.remove(tmp)
        print("dry run: original kept")
    else:
        os.replace(tmp, db)
        print("replaced", db)


if __name__ == "__main__":
    main()
