#!/bin/bash
# isoTar 2 miR-Target predictions for a list of miRNAs, one Slurm array task per
# miRNA. Edit the settings below, then submit from this folder:
#
#   n=$(grep -cvE '^\s*(#|$)' mirnas.txt)      # number of miRNAs in the list
#   sbatch --array=1-$n%20 run_array.sbatch    # %20: at most 20 running at once
#
# Resubmitting is safe: a miRNA whose folder says "succeeded" is skipped, so
# only failed or unfinished ones run again.
#
#SBATCH --account=PAS0000              # <-- your OSC project
#SBATCH --job-name=isotar
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8            # cores per miRNA
#SBATCH --time=03:00:00                # all six tools genome-wide: ~1-1.5 h per miRNA
#SBATCH --output=logs/%x_%A_%a.out

set -euo pipefail

# ---- settings -------------------------------------------------------------
SIF=/fs/ess/PAS0000/isotar/isotar-v2_0.3.41.sif   # <-- the image built in step 2
GENOME=hg38                    # hg19 hg38 mmu rno dme dre cel cfa mml ptr mdo
TOOLS="miRanda miRmap Targetscan RNAhybrid PITA DMISO"
# For rno cfa mml ptr mdo drop Targetscan (no dataset for those species).
# RNAhybrid is by far the slowest (~50 min of the ~1 h per miRNA); leave it out
# for a quick first pass.
LIST=mirnas.txt                # one miRNA per line: <mirna_id> [custom sequence]
RESULTS=results
# ---------------------------------------------------------------------------

WORK=${SLURM_SUBMIT_DIR:-$PWD}
cd "$WORK"
line=$(grep -vE '^\s*(#|$)' "$LIST" | sed -n "${SLURM_ARRAY_TASK_ID}p")
if [ -z "$line" ]; then
  echo "no miRNA on line $SLURM_ARRAY_TASK_ID of $LIST" >&2
  exit 1
fi
read -r MIRNA SEQ _ <<< "$line"
OUT="$WORK/$RESULTS/$MIRNA"

if grep -qs '^succeeded' "$OUT/status.txt"; then
  echo "$MIRNA already succeeded; skipping"
  exit 0
fi
rm -rf "$OUT"   # start a failed or interrupted miRNA from scratch

echo "task $SLURM_ARRAY_TASK_ID: $MIRNA on $(hostname), $SLURM_NTASKS cores, genome $GENOME"
# --cleanenv keeps the host's Python/module environment out of the container.
# -B mounts the work folder inside it at /w: scratch is not mounted by default,
# and the short path keeps miRanda under its 200-character file path limit.
apptainer exec --cleanenv -B "$WORK":/w ${SEQ:+--env MIRNA_SEQ="$SEQ"} "$SIF" \
  bash /w/predict_mirna.sh "$MIRNA" "$GENOME" "/w/$RESULTS/$MIRNA" "$SLURM_NTASKS" $TOOLS
