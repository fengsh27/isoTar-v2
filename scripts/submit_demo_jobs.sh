#!/usr/bin/env bash
# Submit the three demo jobs (one per workflow) to a running isoTar backend,
# then print what to do once they finish: run enrichment and verification once,
# and register them with `python3.6 -m app_v1.demo_jobs mark`.
#
#   scripts/submit_demo_jobs.sh [API_BASE] [WORKFLOW...]
#
# API_BASE defaults to http://localhost:8080. Name one or more workflows
# (mir-target, mir-lncrna, mir-network) to submit only those, e.g. to replace
# a single demo; the default is all three.
#
# Runs from the host (needs curl and python3) or inside the backend container,
# where the image ships it as /opt/scripts/submit_demo_jobs.sh and the default
# API_BASE is the backend itself:
#
#   docker exec -e ISOTAR_CONTAINER=isotar-v2-backend isotar-v2-backend \
#       bash /opt/scripts/submit_demo_jobs.sh
#
# ISOTAR_CONTAINER (default isotar) is the backend container's name, used only
# in the follow-up commands printed at the end; docker-compose.yml names it
# isotar-v2-backend. Inside the container the printed curl commands are
# prefixed with `docker exec <container>`, since API_BASE is then reachable
# only from there. The inputs are the testers' well-known cases on hg38, each with one
# variant so the WT-vs-variant comparison has something to show:
#   miR-Target   hsa-let-7a-5p, six tools, A-to-I edit in the seed (3:A|G);
#                genome-wide, so expect one to a few hours (RNAhybrid).
#   miR-LncRNA   hsa-miR-101-3p, five tools, 6:U|A; genome-wide (~3-4 h).
#   miR-Network  hsa-miR-101-3p on nine pairs: documented miR-101 targets
#                (STMN1, PTGS2, ATG4D, FOS, MYCN, EZH2, MCL1, RAC1) with
#                well-known lncRNAs, each on the transcript the genome-wide
#                lncRNA run supports best (two tools): MALAT1 ENST00000610851,
#                XIST ENST00000650366, KCNQ1OT1 ENST00000597346, SNHG1
#                ENST00000656268, SNHG14 ENST00000546682; NEAT1 ENST00000501122
#                has one. GAPDH is the negative control and stays unbridged.
#                Eight pairs bridge, WT scores 0.18-0.45; the seed variant
#                loses most of them and gains RAC1. restrict_to_pairs: minutes.
#                (The first choice -- MALAT1 ENST00000534336, NEAT1
#                ENST00000499732 -- bridged only MCL1: those transcripts get at
#                most one tool.)
#                The pairs carry the frontend's "Load example pairs" correlations
#                (lib/pairs.ts, HG38_EXAMPLE_PAIRS) -- ILLUSTRATIVE numbers, two
#                left blank to show the default -- so the demo shows the same
#                scores as a visitor running the example. Keep the two in step.
# Both miRNAs have several precursors with the same mature sequence, so the
# variant builder needs an explicit one; the canonical -1 locus is pinned.
# A modification whose base does not match the catalog is rejected at
# submission with the reason: fix the position and re-run.
set -euo pipefail

API="${1:-http://localhost:8080}"
API="${API%/}"
shift || true
WANT="${*:-mir-target mir-lncrna mir-network}"
wants() { case " $WANT " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
CONTAINER="${ISOTAR_CONTAINER:-isotar}"
# Inside the image the API at localhost is the container's own, so the printed
# curl commands must run there too.
IN=""
[ -f /app_v1/demo_jobs.py ] && IN="docker exec $CONTAINER "

submit() {
    local label="$1" body="$2"
    local resp
    resp="$(curl -sS -X POST -H 'Content-Type: application/json' -d "$body" "$API/api/v1/jobs")"
    local job_id
    job_id="$(printf '%s' "$resp" | python3 -c 'import json,sys
d = json.load(sys.stdin)
if "job_id" not in d:
    sys.stderr.write("error: %s\n" % json.dumps(d))
    sys.exit(1)
print(d["job_id"])')" || { echo "$label: submission failed" >&2; exit 1; }
    echo "$label $job_id"
    eval "$3=\$job_id"
}

TARGET_BODY='{
  "workflow": "mir-target", "genome": "hg38",
  "mirna_id": "hsa-let-7a-5p", "pre_id": "hsa-let-7a-1",
  "tools": ["miRanda", "miRmap", "RNAhybrid", "PITA", "Targetscan", "DMISO"],
  "modifications": ["3:A|G"]
}'

LNCRNA_BODY='{
  "workflow": "mir-lncrna", "genome": "hg38",
  "mirna_id": "hsa-miR-101-3p", "pre_id": "hsa-mir-101-1",
  "tools": ["miRanda", "miRmap", "RNAhybrid", "PITA", "DMISO"],
  "modifications": ["6:U|A"]
}'

NETWORK_BODY='{
  "workflow": "mir-network", "genome": "hg38",
  "mirna_ids": ["hsa-miR-101-3p"], "pre_ids": {"hsa-miR-101-3p": "hsa-mir-101-1"},
  "tools": ["miRanda", "miRmap", "RNAhybrid", "PITA", "Targetscan", "DMISO"],
  "variants": {"hsa-miR-101-3p": [{"modifications": ["6:U|A"]}]},
  "restrict_to_pairs": true,
  "pairs": [
    {"gene": "STMN1", "lncrna": "ENST00000610851",
     "corr": {"mirna_gene": 0.72, "mirna_lncrna": 0.64, "gene_lncrna": 0.58}},
    {"gene": "PTGS2", "lncrna": "ENST00000650366",
     "corr": {"mirna_gene": 0.61, "gene_lncrna": 0.47}},
    {"gene": "ATG4D", "lncrna": "ENST00000597346",
     "corr": {"mirna_gene": 0.55, "mirna_lncrna": 0.49, "gene_lncrna": 0.66}},
    {"gene": "FOS",   "lncrna": "ENST00000656268",
     "corr": {"mirna_gene": 0.68, "mirna_lncrna": 0.52, "gene_lncrna": 0.6}},
    {"gene": "MYCN",  "lncrna": "ENST00000546682",
     "corr": {"mirna_gene": 0.59, "mirna_lncrna": 0.71, "gene_lncrna": 0.63}},
    {"gene": "EZH2",  "lncrna": "ENST00000650366",
     "corr": {"mirna_gene": 0.77, "mirna_lncrna": 0.45, "gene_lncrna": 0.69}},
    {"gene": "MCL1",  "lncrna": "ENST00000610851",
     "corr": {"mirna_gene": 0.66, "mirna_lncrna": 0.64, "gene_lncrna": 0.74}},
    {"gene": "RAC1",  "lncrna": "ENST00000501122",
     "corr": {"mirna_lncrna": 0.57, "gene_lncrna": 0.51}},
    {"gene": "GAPDH", "lncrna": "ENST00000610851"}
  ]
}'

echo "submitting demo jobs ($WANT) to $API"
ids=()
if wants mir-target;  then submit "mir-target " "$TARGET_BODY" target_id;   ids+=("$target_id"); fi
if wants mir-lncrna;  then submit "mir-lncrna " "$LNCRNA_BODY" lncrna_id;   ids+=("$lncrna_id"); fi
if wants mir-network; then submit "mir-network" "$NETWORK_BODY" network_id; ids+=("$network_id"); fi

echo
echo "Watch them finish:"
for id in "${ids[@]}"; do
    echo "  ${IN}curl -s $API/api/v1/jobs/$id | python3 -c 'import json,sys; print(json.load(sys.stdin)[\"status\"])'"
done

echo
echo "When they have succeeded, compute what the demos should show, once:"
if wants mir-target; then
    echo "  ${IN}curl -sS -X POST -H 'Content-Type: application/json' -d '{\"organism\": \"Human\"}' \\"
    echo "       $API/api/v1/jobs/$target_id/enrichment"
fi
if wants mir-network; then
    echo "  ${IN}curl -sS -X POST -H 'Content-Type: application/json' -d '{\"tissue\": \"breast\", \"llm_review\": true}' \\"
    echo "       $API/api/v1/jobs/$network_id/verification"
fi
wants mir-lncrna && ! wants mir-target && ! wants mir-network && echo "  (nothing: a miR-LncRNA job has no enrichment or verification)"

echo
echo "Then register them, one job per call (marking replaces that workflow's previous demo):"
for id in "${ids[@]}"; do
    echo "  docker exec -w / $CONTAINER python3.6 -m app_v1.demo_jobs mark $id"
done
echo "  docker exec -w / $CONTAINER python3.6 -m app_v1.demo_jobs list"
