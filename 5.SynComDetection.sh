#!/bin/bash
# =============================================================================
#  5. SynCom detection calls only (fast; runs on the login node, no SLURM job).
#     Uses the results of 4.MappingRNAseq.sh (05_coverm/genome_level.tsv) and
#     00_sample_info/sample_metadata.tsv; nothing is mapped or counted again.
#
#  Usage:
#    bash 5.SynComDetection.sh /path/to/PST-SAL
#    bash 5.SynComDetection.sh /path/to/PST-SAL --fold 5 --min-genes 20   # other thresholds
#  Defaults for the thresholds: DETECT_FOLD and DETECT_MIN_GENE_PCT in helper_scripts/map_config.sh
#
#  sample_metadata.tsv: tab-separated, columns "sample" and "syncom" (+ or -);
#  start from 00_sample_info/sample_metadata_template.tsv.
#
#  Output: 05_coverm/syncom_detection.tsv (+ syncom_detection_settings.txt with the thresholds used)
#  With other thresholds than the defaults, the output is named
#  syncom_detection_fold<F>_genes<G>.tsv, so the default table is kept.
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="$SCRIPT_DIR/helper_scripts/map_config.sh"
CALLS="$SCRIPT_DIR/helper_scripts/detection_calls.sh"
[[ -f "$CONFIG" && -f "$CALLS" ]] || { echo "ERROR: helper_scripts/map_config.sh and detection_calls.sh must be next to this script" >&2; exit 1; }
source "$CONFIG"

EXP=""; FOLD="$DETECT_FOLD"; MINGP="$DETECT_MIN_GENE_PCT"
while (( $# > 0 )); do
  case "$1" in
    --fold) FOLD="${2:-}"; shift 2 ;;
    --min-genes) MINGP="${2:-}"; shift 2 ;;
    -*) die "Unknown option: $1 (allowed: --fold N, --min-genes PCT)" ;;
    *) EXP="$1"; shift ;;
  esac
done
[[ -n "$EXP" && -d "$EXP" ]] || die "Usage: bash 5.SynComDetection.sh /path/to/EXPERIMENT [--fold N] [--min-genes PCT]"
[[ "$FOLD" =~ ^[0-9]+([.][0-9]+)?$ ]]  || die "--fold must be a number (got: $FOLD)"
[[ "$MINGP" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "--min-genes must be a number (got: $MINGP)"
EXP="$(cd "$EXP" && pwd)"

GL="$EXP/05_coverm/genome_level.tsv"
META="$EXP/00_sample_info/sample_metadata.tsv"
[[ -s "$GL" ]] || die "$GL not found: run 4.MappingRNAseq.sh first (its summary job writes this table)"
if [[ ! -s "$META" ]]; then
  die "$META not found.
  Copy $EXP/00_sample_info/sample_metadata_template.tsv to sample_metadata.tsv
  and fill the syncom column with + or - for every sample."
fi

if [[ "$FOLD" == "$DETECT_FOLD" && "$MINGP" == "$DETECT_MIN_GENE_PCT" ]]; then
  OUT="$EXP/05_coverm/syncom_detection.tsv"
else
  OUT="$EXP/05_coverm/syncom_detection_fold${FOLD}_genes${MINGP}.tsv"
fi

N_MAPPED=$(awk -F'\t' 'NR > 1 { s[$1] } END { print length(s) }' "$GL")
log "Detection calls for $(basename "$EXP"): $N_MAPPED mapped samples in genome_level.tsv"
[[ -s "$EXP/00_sample_info/mapping_unfinished.txt" ]] && \
  log "NOTE: $(wc -l < "$EXP/00_sample_info/mapping_unfinished.txt") samples are not mapped yet (00_sample_info/mapping_unfinished.txt)"

bash "$CALLS" "$GL" "$META" "$OUT" "$FOLD" "$MINGP"
echo
log "Written: $OUT"
