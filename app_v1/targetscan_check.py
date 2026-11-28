"""Did a non-human job's TargetScan run on human data?

Before the per-species TargetScan datasets (Datasets/<genome>/3utr, 2026-08-30)
every genome ran TargetScan against the human dataset, and TargetScan was not
yet gated for species with no release (dog, rat, ...). Those jobs' TargetScan
"targets" are human genes. The other tools are unaffected.

The evidence is in the job's own output: TargetScan writes the dataset's
transcript ids, which are human Ensembl ids (ENST...) only for the human
dataset -- mouse is ENSMUST..., zebrafish ENSDARG..., fly FBtr..., worm numeric.
So a non-human job whose TargetScan output holds ENST ids ran on human data.
"""
import glob
import os
import re

HUMAN_TRANSCRIPT = re.compile(r"ENST\d")
HUMAN_GENOMES = ("hg19", "hg38")
SPECIES_NAME = {"mmu": "mouse", "rno": "rat", "cfa": "dog", "mml": "macaque", "ptr": "chimpanzee",
                "mdo": "opossum", "dre": "zebrafish", "dme": "fly", "cel": "worm"}


def ran_on_human_data(output_dir, max_files=3, max_lines=200):
    """True when the first rows of the TargetScan output carry human transcript ids."""
    files = sorted(glob.glob(os.path.join(output_dir, "**", "Targetscan", "*out1*"), recursive=True))
    for path in files[:max_files]:
        try:
            with open(path, "r") as fh:
                next(fh, None)                      # header
                for _, line in zip(range(max_lines), fh):
                    if HUMAN_TRANSCRIPT.match(line):
                        return True
        except (IOError, OSError):
            continue
    return False


def targetscan_warnings(meta, output_dir):
    """[{code: "targetscan_wrong_species", message}] or []."""
    genome = meta.get("genome")
    if genome in HUMAN_GENOMES or "Targetscan" not in (meta.get("tools") or []):
        return []
    if not output_dir or not ran_on_human_data(output_dir):
        return []
    species = SPECIES_NAME.get(genome, genome)
    return [{
        "code": "targetscan_wrong_species",
        "message": ("TargetScan in this {species} job ran on human 3' UTR data (it predates "
                    "isoTar's per-species TargetScan datasets), so its TargetScan targets are human "
                    "genes, not {species} ones. Predictions from the other tools are unaffected. "
                    "Submit the job again for valid TargetScan predictions{note}.").format(
                        species=species,
                        note="" if genome in ("mmu", "dme", "dre", "cel")
                        else ", or leave TargetScan out: it has no {} release".format(species)),
    }]
