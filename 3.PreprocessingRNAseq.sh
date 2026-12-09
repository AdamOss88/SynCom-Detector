#!/bin/bash
# =============================================================================
#  3. Preprocessing of the RNA-seq reads of one experiment
#     trimming + QC (fastp) -> rRNA removal (SortMeRNA) -> host removal (bowtie2
#     vs tomato) -> report (MultiQC + read-count table)
#
#  Layout:
#    3.PreprocessingRNAseq.sh          <- this script (run with bash, not sbatch)
#    helper_scripts/prep_config.sh     <- paths and modules: edit once
#    helper_scripts/prep_00_build_indexes.slurm
#    helper_scripts/prep_01_reads.slurm
#    helper_scripts/prep_02_report.slurm
#    logs/                             <- job logs (created if missing)
#
#  Usage:
#    bash 3.PreprocessingRNAseq.sh /path/to/PST-SAL            # all samples
#    bash 3.PreprocessingRNAseq.sh /path/to/PST-SAL --test     # first sample only
#
#  What it submits:
#    - the index build (only if the tomato or rRNA index is missing; once)
#    - one job per sample (array), MAX_PARALLEL at a time, after the index build
#    - the report, after all samples
#  Re-running it after a failure only redoes the samples that did not finish.
#  Needs the sample sheet from 2.SummarizeSamples.sh (00_sample_info/samplesheet.csv).
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HELPERS="$SCRIPT_DIR/helper_scripts"
CONFIG="$HELPERS/prep_config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found (helper_scripts/ must be next to this script)" >&2; exit 1; }
source "$CONFIG"

check_prep_paths
EXP="${1:-}"; MODE="${2:-}"
[[ -n "$EXP" && -d "$EXP" ]] || die "Usage: bash 3.PreprocessingRNAseq.sh /path/to/EXPERIMENT [--test]"
[[ -z "$MODE" || "$MODE" == "--test" ]] || die "Unknown option: $MODE (only --test is allowed)"
EXP="$(cd "$EXP" && pwd)"
SS="$EXP/00_sample_info/samplesheet.csv"
[[ -s "$SS" ]] || die "Sample sheet not found: $SS (run 2.SummarizeSamples.sh first)"
for f in prep_00_build_indexes.slurm prep_01_reads.slurm prep_02_report.slurm; do
  [[ -f "$HELPERS/$f" ]] || die "$HELPERS/$f not found"
done

# Jobs are submitted from this script's folder: logs go to ./logs and the jobs
# find helper_scripts/prep_config.sh from there.
cd "$SCRIPT_DIR"
mkdir -p logs

if [[ -s "$EXP/00_sample_info/problems.txt" ]]; then
  echo "Note: $EXP/00_sample_info/problems.txt is not empty:"; sed 's/^/  /' "$EXP/00_sample_info/problems.txt"
  read -r -p "Continue anyway? [y/N] " ans; [[ "$ans" == [yY]* ]] || exit 1
fi

submit() { local out; out=$(sbatch "$@") || die "sbatch failed: sbatch $*"; echo "$out" >&2; echo "$out" | grep -o '[0-9]\+' | tail -n 1; }

# ---------------- indexes (submitted only when missing) -----------------------
DEP=""
if host_index_ready && sortmerna_index_ready; then
  log "Indexes ready (host: $HOST_INDEX; rRNA: $SORTMERNA_IDX)"
else
  MARK="$REF_BASE/.index_build_job"
  OLD=""
  [[ -f "$MARK" ]] && OLD="$(cat "$MARK")"
  # Only a pending or running job counts: squeue also lists jobs that ended a few
  # minutes ago, and SLURM refuses a dependency on a job that already failed.
  if [[ -n "$OLD" ]] && squeue -h -j "$OLD" -t PENDING,RUNNING,CONFIGURING -o %i 2>/dev/null | grep -qx "$OLD"; then
    log "Index build already queued/running (job $OLD); samples will wait for it"
    IDX_JID="$OLD"
  elif [[ -n "$OLD" ]]; then
    rm -f "$MARK"
    host_index_ready      || echo "  missing: host index      $HOST_INDEX.1.bt2" >&2
    sortmerna_index_ready || echo "  missing: SortMeRNA index $SORTMERNA_IDX/" >&2
    die "The earlier index build (job $OLD) has ended, but the index above is still missing.
  Check: sacct -j $OLD --format=JobID,State,ExitCode,Elapsed,MaxRSS,WorkDir%60
         ls logs/prep_indexes_${OLD}.*   (in the folder it was submitted from)
  If that job finished correctly, the index was built at another path: compare HOST_INDEX and
  SORTMERNA_IDX in helper_scripts/prep_config.sh. Run this script again to build a new index."
  else
    check_index_inputs
    log "Index missing: submitting the index build (runs once, ~1-3 h)"
    mkdir -p "$REF_BASE"
    IDX_JID=$(submit helper_scripts/prep_00_build_indexes.slurm)
    [[ -n "$IDX_JID" ]] || die "Could not read the job ID of the index build"
    echo "$IDX_JID" > "$MARK"
  fi
  DEP="--dependency=afterok:$IDX_JID"
fi

# ---------------- samples -------------------------------------------------------
mapfile -t SAMPLES < <(tail -n +2 "$SS" | tr -d '\r' | cut -d, -f1 | awk 'NF && !seen[$0]++')
N=${#SAMPLES[@]}
(( N > 0 )) || die "No samples in $SS"
TODO=()
for i in "${!SAMPLES[@]}"; do
  [[ -f "$EXP/03_host_removal/${SAMPLES[$i]}/.done" ]] || TODO+=($((i + 1)))
done
log "$(basename "$EXP"): $N samples, $(( N - ${#TODO[@]} )) already finished, ${#TODO[@]} to run"
if [[ "$MODE" == "--test" ]]; then
  TODO=(1)
  rm -f "$EXP/03_host_removal/${SAMPLES[0]}/.done"
  log "TEST MODE: running only the first sample (${SAMPLES[0]})"
fi

if (( ${#TODO[@]} == 0 )); then
  submit helper_scripts/prep_02_report.slurm "$EXP" >/dev/null
  log "All samples finished; report submitted."
  exit 0
fi

ARRAY=$(IFS=,; echo "${TODO[*]}")
(( ${#TODO[@]} == N && N > 1 )) && ARRAY="1-$N"
ARGS=(--array="${ARRAY}%${MAX_PARALLEL}")
[[ -n "$DEP" ]] && ARGS+=("$DEP")
JID=$(submit "${ARGS[@]}" helper_scripts/prep_01_reads.slurm "$EXP")
[[ -n "$JID" ]] || die "Could not read the job ID of the sample array"
submit --dependency=afterany:"$JID" helper_scripts/prep_02_report.slurm "$EXP" >/dev/null

log "Submitted: samples (array job $JID${DEP:+, after index job ${DEP##*:}}) and the report after them."
log "Follow with: squeue -u \$USER     Logs: $SCRIPT_DIR/logs/"
