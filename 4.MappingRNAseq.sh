#!/bin/bash
# =============================================================================
#  4. Mapping to the SynCom genomes, genome-level and gene-level detection
#     bowtie2 (all SynCom genomes) -> CoverM genome -> featureCounts -> tables,
#     detection calls (SynCom+ vs SynCom- background) and MultiQC
#
#  Layout (next to 3.PreprocessingRNAseq.sh):
#    4.MappingRNAseq.sh                 <- this script (run with bash, not sbatch)
#    helper_scripts/map_config.sh       <- paths, modules, thresholds: edit once
#    helper_scripts/map_00_build_index.slurm
#    helper_scripts/map_01_sample.slurm
#    helper_scripts/map_02_summary.slurm
#
#  Usage:
#    bash 4.MappingRNAseq.sh /path/to/PST-SAL            # all preprocessed samples
#    bash 4.MappingRNAseq.sh /path/to/PST-SAL --test     # first sample only
#
#  CoverM runs from a Singularity/Apptainer image, downloaded on the first run.
#  Only samples whose preprocessing has finished are mapped; run it again later
#  for the rest (mapped samples are skipped, the summary is redone).
#  Optional: 00_sample_info/sample_metadata.tsv (columns: sample, syncom with + or -)
#  enables the detection calls; a template is written by the first summary.
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HELPERS="$SCRIPT_DIR/helper_scripts"
CONFIG="$HELPERS/map_config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found (helper_scripts/ must be next to this script)" >&2; exit 1; }
source "$CONFIG"

check_map_paths
EXP="${1:-}"; MODE="${2:-}"
[[ -n "$EXP" && -d "$EXP" ]] || die "Usage: bash 4.MappingRNAseq.sh /path/to/EXPERIMENT [--test]"
[[ -z "$MODE" || "$MODE" == "--test" ]] || die "Unknown option: $MODE (only --test is allowed)"
EXP="$(cd "$EXP" && pwd)"
SS="$EXP/00_sample_info/samplesheet.csv"
[[ -s "$SS" ]] || die "Sample sheet not found: $SS (run 2.SummarizeSamples.sh first)"
for f in map_00_build_index.slurm map_01_sample.slurm map_02_summary.slurm; do
  [[ -f "$HELPERS/$f" ]] || die "$HELPERS/$f not found"
done
check_syncom_files

# ---------------- CoverM container image (downloaded once, here on the login node) ----
load_container_runtime
if coverm_image_ok; then
  log "CoverM image ready: $COVERM_SIF ($($SING exec "$COVERM_SIF" coverm --version 2>/dev/null | head -n 1))"
else
  log "CoverM image not found: downloading CoverM $COVERM_VERSION from quay.io/biocontainers"
  mkdir -p "$(dirname "$COVERM_SIF")"
  # keep the download cache next to the image (not in the home folder)
  export SINGULARITY_CACHEDIR="$(dirname "$COVERM_SIF")/cache" APPTAINER_CACHEDIR="$(dirname "$COVERM_SIF")/cache"
  TAG=$(curl -fsSL "https://quay.io/api/v1/repository/biocontainers/coverm/tag/?onlyActiveTags=true&limit=100" 2>/dev/null \
        | grep -o "\"name\": *\"${COVERM_VERSION}--[^\"]*\"" | head -n 1 | sed 's/.*"\([^"]*\)"$/\1/' || true)
  [[ -n "$TAG" ]] || die "Could not find a CoverM $COVERM_VERSION image on quay.io (no internet here?). Download it by hand:
  $SING pull $COVERM_SIF docker://quay.io/biocontainers/coverm:<tag from https://quay.io/repository/biocontainers/coverm?tab=tags>"
  log "  image: quay.io/biocontainers/coverm:$TAG"
  rm -f "$COVERM_SIF"
  $SING pull "$COVERM_SIF" "docker://quay.io/biocontainers/coverm:$TAG" || die "Download of the CoverM image failed"
  coverm_image_ok || die "The CoverM image was downloaded but 'coverm --version' does not run in it: $COVERM_SIF"
  log "CoverM image ready: $COVERM_SIF"
fi
[[ -n "$MODULE_SINGULARITY" ]] && mod_unload "$MODULE_SINGULARITY"

cd "$SCRIPT_DIR"
mkdir -p logs
submit() { local out; out=$(sbatch "$@") || die "sbatch failed: sbatch $*"; echo "$out" >&2; echo "$out" | grep -o '[0-9]\+' | tail -n 1; }

# ---------------- SynCom bowtie2 index (submitted only when missing) ------------
DEP=""
if syncom_index_ready; then
  log "SynCom index ready: $SYNCOM_INDEX"
else
  MARK="$(dirname "$SYNCOM_INDEX")/.index_build_job"
  OLD=""; [[ -f "$MARK" ]] && OLD="$(cat "$MARK")"
  # Only a pending or running job counts (see 3.PreprocessingRNAseq.sh)
  if [[ -n "$OLD" ]] && squeue -h -j "$OLD" -t PENDING,RUNNING,CONFIGURING -o %i 2>/dev/null | grep -qx "$OLD"; then
    log "SynCom index build already queued/running (job $OLD)"; IDX_JID="$OLD"
  elif [[ -n "$OLD" ]]; then
    rm -f "$MARK"
    die "The earlier SynCom index build (job $OLD) has ended, but $SYNCOM_INDEX is still missing.
  Check: sacct -j $OLD --format=JobID,State,ExitCode,Elapsed,MaxRSS,WorkDir%60
         ls logs/map_index_${OLD}.*
  Run this script again to build a new index."
  else
    log "SynCom index missing: submitting the index build"
    mkdir -p "$(dirname "$SYNCOM_INDEX")"
    IDX_JID=$(submit helper_scripts/map_00_build_index.slurm)
    [[ -n "$IDX_JID" ]] || die "Could not read the job ID of the index build"
    echo "$IDX_JID" > "$MARK"
  fi
  DEP="--dependency=afterok:$IDX_JID"
fi

# ---------------- samples ready for mapping -------------------------------------
mapfile -t SAMPLES < <(list_samples "$SS")
N=${#SAMPLES[@]}
TODO=(); N_DONE=0; N_WAIT=0
for i in "${!SAMPLES[@]}"; do
  s="${SAMPLES[$i]}"
  if [[ -f "$EXP/04_mapping/$s/.done" ]]; then N_DONE=$((N_DONE + 1))
  elif [[ -f "$EXP/03_host_removal/$s/.done" ]]; then TODO+=($((i + 1)))
  else N_WAIT=$((N_WAIT + 1)); fi
done
log "$(basename "$EXP"): $N samples: $N_DONE mapped, ${#TODO[@]} ready to map, $N_WAIT still in preprocessing"

if [[ "$MODE" == "--test" ]]; then
  first="${SAMPLES[0]}"
  [[ -f "$EXP/03_host_removal/$first/.done" ]] || die "TEST MODE: the first sample ($first) has not finished preprocessing"
  rm -f "$EXP/04_mapping/$first/.done"; TODO=(1)
  log "TEST MODE: mapping only the first sample ($first)"
fi

if (( ${#TODO[@]} == 0 )); then
  (( N_DONE > 0 )) || die "No samples have finished preprocessing yet"
  JID=$(submit ${DEP:+"$DEP"} helper_scripts/map_02_summary.slurm "$EXP")
  log "Nothing new to map; summary submitted (job $JID)."
  exit 0
fi

ARRAY=$(IFS=,; echo "${TODO[*]}")
(( ${#TODO[@]} == N && N > 1 )) && ARRAY="1-$N"
ARGS=(--array="${ARRAY}%${MAX_PARALLEL}")
[[ -n "$DEP" ]] && ARGS+=("$DEP")
JID=$(submit "${ARGS[@]}" helper_scripts/map_01_sample.slurm "$EXP")
[[ -n "$JID" ]] || die "Could not read the job ID of the sample array"
SJID=$(submit --dependency=afterany:"$JID" helper_scripts/map_02_summary.slurm "$EXP")
log "Submitted: ${#TODO[@]} samples (array job $JID${DEP:+, after index job ${DEP##*:}}), summary job $SJID after them."
(( N_WAIT > 0 )) && log "Run this script again when preprocessing has finished, to map the remaining $N_WAIT samples."
log "Follow with: squeue -u \$USER     Logs: $SCRIPT_DIR/logs/"
