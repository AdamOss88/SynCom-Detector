#!/bin/bash
#SBATCH --job-name=map_index
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --constraint=cal
#
# =============================================================================
#  Builds the bowtie2 index of the SynCom reference (all SynCom genomes)
#  if 1.SynComReference.slurm did not. Submitted automatically by
#  4.MappingRNAseq.sh when the index is missing.
# =============================================================================

set -euo pipefail
CONFIG="${SLURM_SUBMIT_DIR:-$PWD}/helper_scripts/map_config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Submit through 4.MappingRNAseq.sh." >&2; exit 1; }
source "$CONFIG"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

if syncom_index_ready; then log "SynCom index exists: $SYNCOM_INDEX (skipped)"; exit 0; fi
[[ -s "$SYNCOM_REF" ]] || die "SynCom reference not found: $SYNCOM_REF"
mkdir -p "$(dirname "$SYNCOM_INDEX")"
mod_load "$MODULE_BOWTIE2"; need bowtie2-build
log "Building bowtie2 index of $SYNCOM_REF"
bowtie2-build --threads "$THREADS" "$SYNCOM_REF" "$SYNCOM_INDEX" > "$(dirname "$SYNCOM_INDEX")/bowtie2-build.log" 2>&1
mod_unload "$MODULE_BOWTIE2"
syncom_index_ready || die "bowtie2-build finished but no index found at $SYNCOM_INDEX"
log "SynCom index ready: $SYNCOM_INDEX"
