#!/usr/bin/env python3
"""Record which transcripts TargetScan scans, and their genes, per assembly.

TargetScan reports hits on its own transcripts, which parse_result translates to
RefSeq through enst_refseq: exact transcript twins only. A quarter of the human
transcripts TargetScan scans have no RefSeq twin -- its representative
transcript of a gene is often an Ensembl model NCBI never mirrored (EZH2's is
ENST00000478654, while RefSeq's five EZH2 records twin other ENSTs) -- and every
hit on one was dropped. miR-101-3p lost its canonical EZH2 site that way, and
1,178 of 5,040 human hit transcripts with it.

This table lets build_enst_to_refseq_map fall back to the gene for those
transcripts. It holds every transcript in the species' TargetScan dataset with
its gene id, so the fallback also knows which RefSeq records TargetScan already
judged through a twin (and must not override).

Input is TargetScan's Gene_info.txt ("Transcript ID, Gene ID, Gene symbol, Gene
description, Species ID, 3P-seq tags, Representative transcript?"), the release
the installed datasets were built from:

    human  tools/TargetScan/Datasets/Gene_info/Gene_info.txt (TargetScan 7.x,
           ships with the image; serves hg19 and hg38)
    mouse  https://www.targetscan.org/mmu_72/mmu_72_data_download/Gene_info.txt.zip
    fly    https://www.targetscan.org/fly_72/fly_72_data_download/Gene_info.txt.zip

Zebrafish (ENSDARG) and worm (Entrez gene) datasets already name genes, so
enst_refseq resolves them at gene level and they need no row here.

Works on a copy next to the database and replaces it only after the checks
pass; records what it did in mapping_source.

    python3 reference_mapping/build_targetscan_transcripts.py \\
        --gene-info GRCh38=tools/TargetScan/Datasets/Gene_info/Gene_info.txt \\
        --gene-info GRCh37=tools/TargetScan/Datasets/Gene_info/Gene_info.txt \\
        --gene-info GRCm38=mmu_Gene_info.txt --gene-info Release6=fly_Gene_info.txt \\
        [--db app_v1/reference_mapping.db] [--dry-run]
"""
import argparse
import hashlib
import os
import shutil
import sqlite3
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DB = os.path.join(HERE, "..", "app_v1", "reference_mapping.db")
# Assemblies whose TargetScan ids are transcripts, with the taxon of their rows.
BUILD_TAXON = {"GRCh38": "9606", "GRCh37": "9606", "GRCm38": "10090", "Release6": "7227"}

SCHEMA = """
CREATE TABLE targetscan_transcript (
    build      TEXT NOT NULL,
    transcript TEXT NOT NULL,   -- unversioned, as TargetScan hits are matched
    gene       TEXT NOT NULL,   -- unversioned Ensembl / FlyBase gene id
    PRIMARY KEY (build, transcript)
) WITHOUT ROWID
"""


def read_gene_info(path, taxon):
    """{transcript: gene} for the rows of `taxon`, versions stripped. Rows whose
    transcript id is not an Ensembl/FlyBase id (TargetScan's CDR1as) are kept
    out: they have no gene to fall back to."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header[:2] != ["Transcript ID", "Gene ID"] or header[4] != "Species ID":
            raise SystemExit("%s: not a TargetScan Gene_info.txt (header %r)" % (path, header[:5]))
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 5 or p[4] != taxon:
                continue
            tx, gene = p[0].split(".")[0], p[1].split(".")[0]
            if tx == gene or not tx or not gene:
                continue
            out[tx] = gene
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--db", default=DEFAULT_DB)
    ap.add_argument("--gene-info", action="append", required=True, metavar="BUILD=PATH",
                    help="assembly and its TargetScan Gene_info.txt; repeat per assembly")
    ap.add_argument("--dry-run", action="store_true", help="build and check the copy, keep the original")
    args = ap.parse_args(argv)

    inputs = {}
    for spec in args.gene_info:
        build, _, path = spec.partition("=")
        if build not in BUILD_TAXON or not path:
            raise SystemExit("--gene-info %r: expected one of %s=PATH" % (spec, ", ".join(sorted(BUILD_TAXON))))
        inputs[build] = path

    db = os.path.abspath(args.db)
    tmp = db + ".tmp"
    shutil.copyfile(db, tmp)
    try:
        conn = sqlite3.connect(tmp)
        conn.execute("DROP TABLE IF EXISTS targetscan_transcript")
        conn.execute(SCHEMA)
        for build, path in sorted(inputs.items()):
            rows = read_gene_info(path, BUILD_TAXON[build])
            if not rows:
                raise SystemExit("%s: no taxon %s rows for %s" % (path, BUILD_TAXON[build], build))
            conn.executemany("INSERT INTO targetscan_transcript VALUES (?, ?, ?)",
                             ((build, tx, gene) for tx, gene in rows.items()))
            twins = conn.execute(
                "SELECT COUNT(*) FROM targetscan_transcript t WHERE t.build = ? AND EXISTS "
                "(SELECT 1 FROM enst_refseq e WHERE e.build = t.build AND e.enst = t.transcript)",
                (build,)).fetchone()[0]
            if twins == 0:
                raise SystemExit("%s: none of its transcripts appear in enst_refseq for %s -- "
                                 "wrong assembly or wrong file?" % (path, build))
            print("%-8s %6d transcripts, %6d with a RefSeq twin, %6d without  (%s)"
                  % (build, len(rows), twins, len(rows) - twins, path))
            conn.execute("INSERT OR REPLACE INTO mapping_source VALUES (?, ?)",
                         ("targetscan_transcript:" + build,
                          "%s sha256=%s rows=%d" % (os.path.basename(path), sha256(path), len(rows))))
        conn.execute("INSERT OR REPLACE INTO mapping_source VALUES (?, ?)",
                     ("targetscan_transcript_built",
                      "%s -- reference_mapping/build_targetscan_transcripts.py"
                      % time.strftime("%Y-%m-%dT%H:%M:%S")))
        conn.commit()
        conn.execute("VACUUM")
        conn.close()
        if args.dry_run:
            print("dry run: %s left unchanged" % db)
            os.remove(tmp)
        else:
            os.replace(tmp, db)
            print("wrote %s" % db)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


if __name__ == "__main__":
    main()
