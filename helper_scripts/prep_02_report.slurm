#!/bin/bash
#SBATCH --job-name=prep_report
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --constraint=cal
#
# =============================================================================
#  After all samples: MultiQC report (fastp, SortMeRNA, bowtie2) and one table
#  of read counts per sample. Submitted by 3.PreprocessingRNAseq.sh to start
#  when all samples have finished.
#  Output: 00_sample_info/preprocessing_summary.tsv
#          00_sample_info/multiqc_preprocessing/preprocessing_multiqc.html
# =============================================================================

set -euo pipefail
shopt -s nullglob
CONFIG="${SLURM_SUBMIT_DIR:-$PWD}/helper_scripts/prep_config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Submit through 3.PreprocessingRNAseq.sh (or from the folder that contains helper_scripts/)." >&2; exit 1; }
source "$CONFIG"

EXP="${1:-}"
[[ -n "$EXP" && -d "$EXP" ]] || die "Usage: sbatch helper_scripts/prep_02_report.slurm /path/to/EXPERIMENT"
EXP="$(cd "$EXP" && pwd)"
INFO="$EXP/00_sample_info"
SS="$INFO/samplesheet.csv"
[[ -s "$SS" ]] || die "Sample sheet not found: $SS"

# ---------------- read-count table ---------------------------------------------
SUMMARY="$INFO/preprocessing_summary.tsv"
mapfile -t SAMPLES < <(tail -n +2 "$SS" | tr -d '\r' | cut -d, -f1 | awk 'NF && !seen[$0]++')
first=1; missing=()
for s in "${SAMPLES[@]}"; do
  f="$EXP/03_host_removal/$s/$s.read_counts.tsv"
  if [[ -f "$EXP/03_host_removal/$s/.done" && -s "$f" ]]; then
    if (( first )); then cat "$f" > "$SUMMARY"; first=0; else tail -n +2 "$f" >> "$SUMMARY"; fi
  else
    missing+=("$s")
  fi
done
(( first == 0 )) || die "No finished samples yet in $EXP/03_host_removal"
log "Read counts for $(( ${#SAMPLES[@]} - ${#missing[@]} )) of ${#SAMPLES[@]} samples: $SUMMARY"
if (( ${#missing[@]} > 0 )); then
  printf '%s\n' "${missing[@]}" > "$INFO/preprocessing_unfinished.txt"
  log "NOT finished (${#missing[@]}): ${missing[*]}"
  log "  -> check logs/prep_reads_*; resubmit with: bash 3.PreprocessingRNAseq.sh $EXP (finished samples are skipped)"
else
  rm -f "$INFO/preprocessing_unfinished.txt"
fi

# ---------------- MultiQC -------------------------------------------------------
mod_load "$MODULE_MULTIQC"; need multiqc
multiqc --force --fn_as_s_name -m fastp -m sortmerna -m bowtie2 \
  -o "$INFO/multiqc_preprocessing" -n preprocessing_multiqc.html \
  "$EXP/01_fastp" "$EXP/02_sortmerna" "$EXP/03_host_removal"
mod_unload "$MODULE_MULTIQC"

# ---------------- overview ------------------------------------------------------
echo
awk -F'\t' 'NR > 1 { n++; raw += $2; cl += $5; r += $7; h += $8
                     if (n == 1 || $9 < mn) mn = $9; if ($9 > mx) mx = $9 }
  END { printf "%d samples: %.1f M raw read pairs -> %.1f M clean (%.1f%%)\n", n, raw / 1e6, cl / 1e6, (raw ? 100 * cl / raw : 0)
        printf "mean rRNA %.1f%%, mean host %.1f%%, clean per sample %.1f-%.1f%% of raw\n", r / n, h / n, mn, mx }' "$SUMMARY"
log "MultiQC report: $INFO/multiqc_preprocessing/preprocessing_multiqc.html"
