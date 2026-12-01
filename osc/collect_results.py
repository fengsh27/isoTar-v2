#!/usr/bin/env python3
"""Combine the per-miRNA results of an isoTar 2 batch run into three tables.

    python3 collect_results.py <results_dir>

<results_dir> holds one folder per miRNA, as written by predict_mirna.sh
(<results_dir>/<mirna>/output/predictions.csv). Writes into <results_dir>:

  run_summary.csv          one row per miRNA folder: status, genome, precursor,
                           tools, and how many targets were predicted
  targets_by_transcript.csv  one row per miRNA x RefSeq transcript, with the
                           number of tools that predict it and which ones. This
                           is what the website counts as targets.
  targets_by_gene.csv      one row per miRNA x gene: a gene counts as predicted
                           by a tool when the tool predicts any of its RefSeq
                           transcripts

Both target tables are sorted by miRNA, then by number of tools (most first).
Standard library only; runs with Python 3.6 or later.
"""
import csv
import json
import os
import sys
from collections import OrderedDict


def read_predictions(path):
    """{gene_id: {"info": row, "tools": set}} from one predictions.csv."""
    targets = OrderedDict()
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            entry = targets.setdefault(row["gene_id"], {"info": row, "tools": set()})
            entry["tools"].add(row["tool"])
    return targets


def main(results_dir):
    summary, by_tx, by_gene = [], [], []
    for name in sorted(os.listdir(results_dir)):
        folder = os.path.join(results_dir, name)
        job_json = os.path.join(folder, "job.json")
        status_file = os.path.join(folder, "status.txt")
        if not os.path.isfile(job_json) and not os.path.isfile(status_file):
            continue  # not a miRNA folder
        job = {}
        if os.path.isfile(job_json):  # absent when the miRNA failed before prediction
            with open(job_json) as fh:
                job = json.load(fh)
        status = open(status_file).read().strip() if os.path.exists(status_file) else "not run"
        csv_path = os.path.join(folder, "output", "predictions.csv")
        targets = read_predictions(csv_path) if status.startswith("succeeded") and os.path.exists(csv_path) else {}
        tools_run = job.get("tools", [])
        mirna = job.get("mirna_id", name)

        genes = OrderedDict()
        for gene_id, entry in targets.items():
            info, tools = entry["info"], entry["tools"]
            by_tx.append([mirna, gene_id, info["gene_label"], info["gene_name"], info["ensembl_gene"],
                          info["ensembl_transcript"], len(tools), ";".join(sorted(tools))])
            key = info["gene_label"] or info["ensembl_gene"] or gene_id
            g = genes.setdefault(key, {"info": info, "tools": set(), "transcripts": []})
            g["tools"] |= tools
            g["transcripts"].append(gene_id)
        for key, g in genes.items():
            by_gene.append([mirna, key, g["info"]["gene_name"], g["info"]["ensembl_gene"],
                            len(g["tools"]), ";".join(sorted(g["tools"])), len(g["transcripts"]),
                            ";".join(g["transcripts"])])

        all_tools = sum(1 for e in targets.values() if len(e["tools"]) == len(tools_run)) if tools_run else 0
        summary.append([mirna, status, job.get("genome", ""), job.get("pre_id", ""), job.get("mirna_seq", ""),
                        ";".join(tools_run), len(targets), len(genes), all_tools])

    def write(fname, header, rows, sort_key=None):
        if sort_key:
            rows.sort(key=sort_key)
        with open(os.path.join(results_dir, fname), "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(header)
            w.writerows(rows)

    write("run_summary.csv",
          ["mirna", "status", "genome", "pre_id", "custom_sequence", "tools_run",
           "target_transcripts", "target_genes", "transcripts_all_tools"], summary)
    write("targets_by_transcript.csv",
          ["mirna", "refseq_transcript", "gene_label", "gene_name", "ensembl_gene", "ensembl_transcript",
           "n_tools", "tools"], by_tx, sort_key=lambda r: (r[0], -r[6], r[2] or "", r[1]))
    write("targets_by_gene.csv",
          ["mirna", "gene", "gene_name", "ensembl_gene", "n_tools", "tools", "n_transcripts",
           "refseq_transcripts"], by_gene, sort_key=lambda r: (r[0], -r[4], r[1]))

    failed = [r[0] for r in summary if not r[1].startswith("succeeded")]
    print("{} miRNA folders; {} succeeded; {} transcript rows, {} gene rows".format(
        len(summary), len(summary) - len(failed), len(by_tx), len(by_gene)))
    if failed:
        print("not succeeded (see run_summary.csv and the job logs): " + ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
