#!/bin/bash
# Predict the gene targets of ONE miRNA with the isoTar 2 tools, inside the
# backend image (Apptainer on OSC, or Docker). This is the miR-Target workflow
# of the web server without the web server: the same tool runners, the same
# parsing, and the same consensus table (predictions.csv).
#
# Usage (inside the container):
#   predict_mirna.sh <mirna_id> <genome> <out_dir> <cores> <tool> [<tool> ...]
#   MIRNA_SEQ=UGAGGUAG... predict_mirna.sh my_custom_mir <genome> ...   # custom sequence
#   PRE_ID=hsa-let-7a-1 predict_mirna.sh hsa-let-7a-5p ...   # choose the precursor
#
#   mirna_id  a miRBase mature ID for the genome's species, e.g. hsa-let-7a-5p;
#             or any name ([A-Za-z0-9._-]) when MIRNA_SEQ holds a custom
#             17-30 nt mature sequence
#   genome    hg19 hg38 mmu rno dme dre cel cfa mml ptr mdo
#   tools     miRanda miRmap Targetscan RNAhybrid PITA DMISO (spelled exactly so)
#
# A miRNA from several precursors (hsa-let-7a-5p has three) needs one named.
# Without PRE_ID the first one miRBase lists is used, as the web wizard does by
# default; the mature sequence, and so the prediction, is the same either way.
#
# Writes into <out_dir>:
#   job.json            the genome (read when the results are parsed) and inputs
#   mirna.fa            the mature miRNA sequence that was predicted
#   output/             raw output of each tool, plus:
#   output/predictions.csv   one row per predicted target with the tools that predict it
#   output/result.db         the same, as SQLite
#   status.txt          "succeeded", or "failed: <step>"
set -euo pipefail

if [ "$#" -lt 5 ]; then
  sed -n '2,/^set -euo/p' "$0" | sed '$d' >&2
  exit 2
fi
MIRNA_ID=$1; GENOME=$2; OUT_DIR=$3; CORES=$4; shift 4; TOOLS=("$@")

case "$GENOME" in
  hg19|hg38|mmu|rno|dme|dre|cel|cfa|mml|ptr|mdo) ;;
  *) echo "unknown genome '$GENOME'" >&2; exit 2 ;;
esac
for t in "${TOOLS[@]}"; do
  case "$t" in
    miRanda|miRmap|Targetscan|RNAhybrid|PITA|DMISO) ;;
    *) echo "unknown tool '$t' (use miRanda miRmap Targetscan RNAhybrid PITA DMISO)" >&2; exit 2 ;;
  esac
  # TargetScan ships datasets for these genomes only; the server refuses the rest.
  if [ "$t" = Targetscan ] && ! [[ "$GENOME" =~ ^(hg19|hg38|mmu|dme|dre|cel)$ ]]; then
    echo "Targetscan has no dataset for $GENOME; drop it from the tool list" >&2; exit 2
  fi
done

mkdir -p "$OUT_DIR/output"
OUT_DIR=$(cd "$OUT_DIR" && pwd)
# miRanda aborts ("stack smashing detected") when a file path passes 200
# characters. Its longest one is below; run_array.sbatch keeps paths short by
# mounting the work folder at /w.
longest="$OUT_DIR/output/miRanda/Seq_0_miRanda_results_temp_3utr_part999.out"
if [ "${#longest}" -gt 200 ]; then
  echo "output path too long for miRanda (${#longest} > 200 characters): $OUT_DIR" >&2
  echo "use a shorter folder, e.g. bind the work folder to /w (apptainer -B \"\$PWD\":/w)" >&2
  exit 2
fi
STATUS="$OUT_DIR/status.txt"
echo "running" > "$STATUS"
fail() { echo "failed: $1" > "$STATUS"; echo "[$MIRNA_ID] FAILED at $1" >&2; exit 1; }

echo "[$MIRNA_ID] 1/4 miRNA sequence"
PRE_ID=${PRE_ID:-}
if [ -n "${MIRNA_SEQ:-}" ]; then
  python2.7 /opt/v2/mirna_processing.py "$MIRNA_ID" --seq "$MIRNA_SEQ" -o "$OUT_DIR/mirna.fa" \
    || fail "mirna_processing (custom sequence must be 17-30 nt of ACGTU)"
else
  process() {
    python2.7 /opt/v2/mirna_processing.py "$MIRNA_ID" --strict ${PRE_ID:+--pre-id "$PRE_ID"} \
      -o "$OUT_DIR/mirna.fa" > "$OUT_DIR/mirna_processing.log" 2>&1
  }
  if ! process; then
    # "Multiple precursor sequences available for X. Please specify one with --pre-id: a, b, c"
    listed=$(sed -n 's/.*Please specify one with --pre-id: //p' "$OUT_DIR/mirna_processing.log")
    if [ -z "$PRE_ID" ] && [ -n "$listed" ]; then
      PRE_ID=${listed%%,*}
      echo "[$MIRNA_ID] several precursors ($listed); using $PRE_ID"
      process || { cat "$OUT_DIR/mirna_processing.log" >&2; fail "mirna_processing"; }
    else
      cat "$OUT_DIR/mirna_processing.log" >&2
      fail "mirna_processing (is '$MIRNA_ID' a miRBase ID of this species?)"
    fi
  fi
fi

# The result parser walks up from output/ to this file for the genome; without
# it a non-human run would be parsed as hg38 and lose its TargetScan targets.
tools_json=$(printf '"%s",' "${TOOLS[@]}"); tools_json="[${tools_json%,}]"
cat > "$OUT_DIR/job.json" <<EOF
{"workflow": "mir-target", "mirna_id": "$MIRNA_ID", "genome": "$GENOME",
 "pre_id": "$PRE_ID", "tools": $tools_json, "mirna_seq": "${MIRNA_SEQ:-}",
 "isotar_version": "${ISOTAR_VERSION:-unknown}"}
EOF

# Same two groups as the server: miRmap needs Python 3.11, the rest 3.6. One
# group failing keeps the other's results, as on the server.
OTHER=(); RUN_MIRMAP=0
for t in "${TOOLS[@]}"; do [ "$t" = miRmap ] && RUN_MIRMAP=1 || OTHER+=("$t"); done
ERRORS=()
if [ "${#OTHER[@]}" -gt 0 ]; then
  echo "[$MIRNA_ID] 2/4 ${OTHER[*]}"
  python3.6 /opt/v2/mirna_predicting.py -c "$CORES" -i "$OUT_DIR/mirna.fa" -t "${OTHER[@]}" \
    -g "$GENOME" -tt gene -o "$OUT_DIR/output" || ERRORS+=("${OTHER[*]}")
fi
if [ "$RUN_MIRMAP" = 1 ]; then
  echo "[$MIRNA_ID] 3/4 miRmap"
  python3.11 /opt/v2/mirna_predicting.py -c "$CORES" -i "$OUT_DIR/mirna.fa" -t miRmap \
    -g "$GENOME" -tt gene -o "$OUT_DIR/output" || ERRORS+=("miRmap")
fi
GROUPS_RUN=$(( (${#OTHER[@]} > 0 ? 1 : 0) + RUN_MIRMAP ))
if [ "${#ERRORS[@]}" -ge "$GROUPS_RUN" ]; then
  fail "every tool group failed (${ERRORS[*]})"
fi

echo "[$MIRNA_ID] 4/4 consensus table"
(cd / && python3.6 -c 'import sys; from app_v1.result_db import ensure_db; ensure_db(sys.argv[1])' \
  "$OUT_DIR/output") || fail "building predictions.csv"

if [ "${#ERRORS[@]}" -gt 0 ]; then
  echo "succeeded with errors: ${ERRORS[*]} failed" > "$STATUS"
else
  echo "succeeded" > "$STATUS"
fi
rows=$(($(wc -l < "$OUT_DIR/output/predictions.csv") - 1))
echo "[$MIRNA_ID] done: $rows rows in $OUT_DIR/output/predictions.csv ($(cat "$STATUS"))"
