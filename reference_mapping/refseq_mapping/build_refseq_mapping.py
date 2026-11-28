#!/usr/bin/env python3
"""Build one RefSeq -> gene / Ensembl mapping file per isoTar 3' UTR reference.

For every protein-coding RefSeq record (NM_ / XM_) in a reference FASTA it writes:

    refseq_id           accession.version exactly as in the reference
    gene_symbol         NCBI's current symbol for the gene; the reference's own
                        annotation name when NCBI has no current gene for it
    gene_description    NCBI's current description (blank when unknown)
    ncbi_gene_id        current NCBI Gene ID (retired/merged ids followed through
                        gene_history; blank when withdrawn or unknown)
    ensembl_gene        Ensembl gene id(s), "|"-joined when NCBI links several
    ensembl_transcript  Ensembl transcript id(s) for an exact transcript match,
                        else blank
    match_level         transcript | gene_id | symbol | none -- how the Ensembl
                        gene was found:
                          transcript  the RefSeq record itself has an Ensembl twin
                          gene_id     via the record's NCBI Gene ID
                          symbol      via the gene symbol (no Gene ID available)
                          none        no Ensembl id

Only the "transcript" level identifies the matching Ensembl transcript; the
others identify the gene, so several RefSeq isoforms share one ensembl_gene.

Inputs (see SOURCES.txt for URLs and release dates), all under --inputs:
    ncbi_dl/gene2ensembl.gz                NCBI Gene -> Ensembl
    ucsc_dl/gene_history.gz                NCBI retired/merged Gene IDs
    ucsc_dl/<Species>.gene_info.gz         NCBI genes per species
    ucsc_dl/<db>_ncbiRefSeqLink.txt.gz     UCSC RefSeq annotation (symbol + Gene ID)
    ucsc_dl/{rat,opossum}_hub.ncbiRefSeq.gtf.gz  UCSC GenArk annotation (symbol only)
    ensembl_dl/{celegans,dmelanogaster}_stamped.tsv  Ensembl 116 BioMart RefSeq xrefs
and the transcript-level maps in --maps (<name>_RefSeq_to_Ensembl.tsv,
human_NM_to_Ensembl.tsv), and the reference FASTAs in --refs.

Usage:
    python3 build_refseq_mapping.py --inputs DIR --maps ~/temp --refs \
        isoTar-v2/v2/opt/reference_files --out ~/temp/refseq_mapping
"""
import argparse
import collections
import gzip
import os
import re

# reference, taxon, reference FASTA, UCSC annotation, NCBI gene_info, transcript-level map
REFERENCES = [
    ("hsa_hg38", "9606", "hsa_HG38_only_3UTRs.fasta", "hg38_ncbiRefSeqLink.txt.gz", "Homo_sapiens", "human_NM_to_Ensembl.tsv"),
    ("hsa_hg19", "9606", "hsa_HG19_only_3UTRs.fasta", "hg19_ncbiRefSeqLink.txt.gz", "Homo_sapiens", "human_NM_to_Ensembl.tsv"),
    ("mmu_mm10", "10090", "mmu_GRCm38_3UTRs.fasta", "mm10_ncbiRefSeqLink.txt.gz", "Mus_musculus", "mouse_RefSeq_to_Ensembl.tsv"),
    ("rno_rn6", "10116", "rno_RGSC6_rn6_3UTRs.fasta", "rat_hub.ncbiRefSeq.gtf.gz", "Rattus_norvegicus", "rat_RefSeq_to_Ensembl.tsv"),
    ("cfa_canFam3", "9615", "cfa_CanFam3.1_3UTRs.fasta", "canFam3_ncbiRefSeqLink.txt.gz", "Canis_familiaris", "dog_RefSeq_to_Ensembl.tsv"),
    ("mml_rheMac8", "9544", "mml_Mmul_8.0.1_3UTRs.fasta", "rheMac8_ncbiRefSeqLink.txt.gz", "Macaca_mulatta", "macaque_RefSeq_to_Ensembl.tsv"),
    ("ptr_panTro5", "9598", "ptr_Pan_tro3.0_3UTRs.fasta", "panTro5_ncbiRefSeqLink.txt.gz", "Pan_troglodytes", "chimpanzee_RefSeq_to_Ensembl.tsv"),
    ("mdo_monDom5", "13616", "mdo_MonDom5_3UTRs.fasta", "opossum_hub.ncbiRefSeq.gtf.gz", "Monodelphis_domestica", "opossum_RefSeq_to_Ensembl.tsv"),
    ("dre_danRer11", "7955", "dre_GRCz11_3UTRs.fasta", "danRer11_ncbiRefSeqLink.txt.gz", "Danio_rerio", "zebrafish_RefSeq_to_Ensembl.tsv"),
    ("dme_dm6", "7227", "dme_Release6_3UTRs.fasta", "dm6_ncbiRefSeqLink.txt.gz", "Drosophila_melanogaster", "fly_RefSeq_to_Ensembl.tsv"),
    ("cel_ce11", "6239", "cel_WBcel235_3UTRs.fasta", "ce11_ncbiRefSeqLink.txt.gz", "Caenorhabditis_elegans", "worm_RefSeq_to_Ensembl.tsv"),
]
COLUMNS = ["refseq_id", "gene_symbol", "gene_description", "ncbi_gene_id",
           "ensembl_gene", "ensembl_transcript", "match_level"]
XREF = re.compile(r"(?:Ensembl:|FLYBASE:|WormBase:)((?:ENS[A-Z]*G\d+)|FBgn\d+|WBGene\d+)")
REFSEQ = re.compile(r"_((?:NM|XM)_\d+\.\d+)")


def nov(acc):
    return acc.split(".")[0]


def load_ncbi(inputs, taxa):
    g2e = collections.defaultdict(lambda: collections.defaultdict(set))
    with gzip.open(os.path.join(inputs, "ncbi_dl", "gene2ensembl.gz"), "rt") as f:
        for line in f:
            tax = line.split("\t", 1)[0]
            if tax in taxa:
                p = line.split("\t")
                g2e[tax][p[1]].add(p[2])
    history = collections.defaultdict(dict)
    with gzip.open(os.path.join(inputs, "ucsc_dl", "gene_history.gz"), "rt") as f:
        for line in f:
            tax = line.split("\t", 1)[0]
            if tax in taxa:
                p = line.split("\t")
                history[tax][p[2]] = p[1]   # discontinued id -> current id ('-' = withdrawn)
    return g2e, history


def load_annotation(path):
    """accession.version -> (symbol, NCBI Gene ID or None)."""
    out = {}
    with gzip.open(path, "rt") as f:
        if path.endswith("Link.txt.gz"):
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 7:          # a description with embedded newlines splits a row
                    continue
                out[p[0]] = (p[2], p[6] if p[6] not in ("", "0") else None)
        else:
            for line in f:
                if "\ttranscript\t" not in line:
                    continue
                tid = re.search(r'transcript_id "([^"]+)"', line)
                name = re.search(r'gene_name "([^"]+)"', line)
                if tid and name:
                    out[tid.group(1)] = (name.group(1), None)
    return out


def load_gene_info(path, tax):
    info, sym2gid, xrefs = {}, collections.defaultdict(set), collections.defaultdict(set)
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[0] != tax:
                continue
            info[p[1]] = (p[2], p[8] if p[8] != "-" else "")
            sym2gid[p[2]].add(p[1])
            for syn in p[4].split("|"):
                if syn != "-":
                    sym2gid[syn].add(p[1])
            xrefs[p[1]].update(XREF.findall(p[5]))
    return info, sym2gid, xrefs


def load_transcript_map(path):
    """versionless RefSeq -> (ensembl transcripts, ensembl genes)."""
    tx, genes = collections.defaultdict(set), collections.defaultdict(set)
    with open(path) as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) == 3 and p[0]:
                tx[nov(p[0])].add(p[1])
                genes[nov(p[0])].add(p[2])
    return tx, genes


def build(ref_name, tax, fasta, annotation, gene_info, tmap, args, g2e, history):
    def current(gid):
        hops = 0
        while gid in history[tax] and hops < 10:
            gid, hops = history[tax][gid], hops + 1
        return None if gid == "-" else gid

    records = []
    with open(os.path.join(args.refs, fasta)) as f:
        for line in f:
            if line.startswith(">"):
                m = REFSEQ.search(line)
                if m:
                    records.append(m.group(1))
    records = sorted(set(records))
    ann = load_annotation(os.path.join(args.inputs, "ucsc_dl", annotation))
    info, sym2gid, xrefs = load_gene_info(os.path.join(args.inputs, "ucsc_dl", gene_info + ".gene_info.gz"), tax)
    tx_map, tx_genes = load_transcript_map(os.path.join(args.maps, tmap))

    def ensembl_of(gid):
        return g2e[tax].get(gid, set()) | xrefs.get(gid, set())

    levels = collections.Counter()
    out_path = os.path.join(args.out, "%s_RefSeq_mapping.tsv" % ref_name)
    with open(out_path, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for acc in records:
            name, gid = ann.get(acc, (None, None))
            if not gid and name and name.startswith("LOC") and name[3:].isdigit():
                gid = name[3:]                     # LOC<Gene ID>
            gid = current(gid) if gid else None
            if not gid and name:
                cands = {current(g) for g in sym2gid.get(name, ())} - {None}
                if len(cands) == 1:
                    gid = cands.pop()
                    via_symbol = True
                else:
                    via_symbol = False
            else:
                via_symbol = False
            symbol, description = info.get(gid, (name or "", "")) if gid else (name or "", "")

            ens_tx = tx_map.get(nov(acc), set())
            if ens_tx:
                ens_gene, level = tx_genes[nov(acc)], "transcript"
            elif gid and ensembl_of(gid):
                ens_gene, level = ensembl_of(gid), ("symbol" if via_symbol else "gene_id")
            else:
                # The Gene ID (if any) has no Ensembl link: try the annotation
                # name, accepting it only when it leads to exactly one gene.
                by_name = set()
                if name:
                    for g in {current(g) for g in sym2gid.get(name, ())} - {None}:
                        by_name |= ensembl_of(g)
                if len(by_name) == 1:
                    ens_gene, level = by_name, "symbol"
                else:
                    ens_gene, level = set(), "none"
            levels[level] += 1
            out.write("\t".join([acc, symbol, description, gid or "", "|".join(sorted(ens_gene)),
                                 "|".join(sorted(ens_tx)), level]) + "\n")
    return out_path, len(records), levels


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--maps", required=True)
    ap.add_argument("--refs", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    g2e, history = load_ncbi(args.inputs, {r[1] for r in REFERENCES})
    print("%-13s %7s  %-10s %-8s %-8s %-6s  ensembl" % ("reference", "records", "transcript", "gene_id", "symbol", "none"))
    for ref in REFERENCES:
        path, n, lv = build(*ref, args=args, g2e=g2e, history=history)
        print("%-13s %7d  %-10d %-8d %-8d %-6d  %5.1f%%   -> %s" % (
            ref[0], n, lv["transcript"], lv["gene_id"], lv["symbol"], lv["none"],
            100.0 * (n - lv["none"]) / n, os.path.basename(path)))


if __name__ == "__main__":
    main()
