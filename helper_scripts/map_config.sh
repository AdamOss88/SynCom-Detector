# =============================================================================
#  Settings for 4.MappingRNAseq.sh and the map_* scripts in helper_scripts/.
#  This file is read by the scripts, not run on its own. Edit the paths below once.
# =============================================================================

# ----------------------------- SynCom reference -------------------------------
# Output folder of 1.SynComReference.slurm (its OUT_DIR)
SYNCOM_DIR="/path/to/syncom_reference"                            # EDIT
SYNCOM_REF="$SYNCOM_DIR/04_reference/syncom_reference.fna"        # all SynCom genomes
GENOME_DEF="$SYNCOM_DIR/04_reference/genome_definition.tsv"       # genome <tab> contig
SYNCOM_GFF="$SYNCOM_DIR/04_reference/syncom_annotation.gff3"      # Bakta annotation (SynCom genomes)
GENOME_META="$SYNCOM_DIR/04_reference/genome_metadata.tsv"        # labels and names of the SynCom genomes
SYNCOM_INDEX="$SYNCOM_DIR/05_index/syncom_reference"              # bowtie2 index prefix (built here if missing)

# ----------------------------- modules ---------------------------------------
MODULE_BOWTIE2="bowtie/2.5.4"
MODULE_SAMTOOLS="samtools/1.25"
MODULE_SUBREAD="subread/2.1.1"   # provides featureCounts
MODULE_MULTIQC="multiqc/1.35"

# CoverM has no module: it runs from a Singularity/Apptainer image.
# 4.MappingRNAseq.sh downloads the image once (on the login node) if COVERM_SIF does not exist.
COVERM_SIF="/path/to/resources/containers/coverm_0.7.0.sif"     # EDIT: where the image is kept
COVERM_VERSION="0.7.0"           # version taken from quay.io/biocontainers/coverm when downloading
MODULE_SINGULARITY="apptainer/1.5.3"  # module providing apptainer/singularity;
                                      # empty = the command is already available without a module

# ----------------------------- parameters ------------------------------------
MIN_IDENTITY=97        # CoverM: minimum read identity to the genome (%)
MIN_ALIGNED=90         # CoverM: minimum part of the read that must be aligned (%)
MIN_MAPQ=10            # CoverM and featureCounts: ignore reads that fit about equally well
                       # on two places (e.g. two related genomes); 0 = keep all
STRANDEDNESS=0         # featureCounts -s: 0 unstranded, 1 stranded, 2 reverse-stranded
                       # (most dUTP/Illumina stranded kits are 2; 0 is safe for presence/absence)
GENE_MIN_READS=5       # a gene counts as "detected" in a sample with at least this many read pairs

# Detection calls (only when 00_sample_info/sample_metadata.tsv says which samples are SynCom+ / SynCom-)
DETECT_FOLD=10         # SynCom+ sample must be >= this many times the SynCom- background (reads per million)
DETECT_MIN_GENE_PCT=25 # ... and have reads on at least this % of the genome's genes

MAX_PARALLEL=10        # samples mapped at the same time (array throttle)

# ----------------------------- shared functions ------------------------------
log()  { echo "[$(date '+%F %T')] $*"; }
die()  { echo "ERROR: $*" >&2; exit 1; }

if ! type module >/dev/null 2>&1; then
  for init in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do
    if [[ -f "$init" ]]; then set +u; source "$init"; set -u; break; fi
  done
fi
mod_load()   { set +u; module load "$1" || die "Could not load module $1"; set -u; }
mod_unload() { set +u; module unload "$1" >/dev/null 2>&1 || true; set -u; }
need()       { command -v "$1" >/dev/null 2>&1 || die "'$1' not found (check the module name in map_config.sh)"; }

# Temporary folder on the compute node's local disk, removed when the job ends
make_local_tmp() {
  [[ -n "${SLURM_JOB_ID:-}" ]] || die "This step must run as a SLURM job on a compute node (submit it with sbatch)"
  [[ -n "${LOCALSCRATCH:-}" && -d "${LOCALSCRATCH:-}" ]] || die "LOCALSCRATCH is not available on node $(hostname)"
  MYLOCALSCRATCH="$LOCALSCRATCH/${USER:-$(id -un)}/$SLURM_JOB_ID"
  mkdir -p "$MYLOCALSCRATCH" || die "Cannot create $MYLOCALSCRATCH"
  trap 'rm -rf "$MYLOCALSCRATCH"' EXIT
  log "Local temporary folder: $MYLOCALSCRATCH ($(df -Ph "$MYLOCALSCRATCH" | awk 'NR == 2 { print $4 }') free)"
}

# Container runtime (apptainer or singularity) -> $SING
load_container_runtime() {
  [[ -n "$MODULE_SINGULARITY" ]] && mod_load "$MODULE_SINGULARITY"
  if command -v apptainer >/dev/null 2>&1; then SING=apptainer
  elif command -v singularity >/dev/null 2>&1; then SING=singularity
  else die "Neither apptainer nor singularity found (set MODULE_SINGULARITY in map_config.sh)"; fi
}
coverm_image_ok() { [[ -s "$COVERM_SIF" ]] && $SING exec "$COVERM_SIF" coverm --version >/dev/null 2>&1; }

syncom_index_ready() { [[ -s "$SYNCOM_INDEX.1.bt2" || -s "$SYNCOM_INDEX.1.bt2l" ]]; }
# Stop early if the paths were not filled in
check_map_paths() {
  [[ "$SYNCOM_DIR" != /path/to* ]] || die "SYNCOM_DIR is still the placeholder '$SYNCOM_DIR'. Edit helper_scripts/map_config.sh."
  [[ "$COVERM_SIF" != /path/to* ]] || die "COVERM_SIF is still the placeholder '$COVERM_SIF'. Edit helper_scripts/map_config.sh."
}
check_syncom_files() {
  local f
  for f in "$SYNCOM_REF" "$GENOME_DEF" "$SYNCOM_GFF" "$GENOME_META"; do
    [[ -s "$f" ]] || die "SynCom reference file not found: $f (check SYNCOM_DIR in map_config.sh)"
  done
}
# Sample names in sample-sheet order (array task N = N-th sample)
list_samples() { tail -n +2 "$1" | tr -d '\r' | cut -d, -f1 | awk 'NF && !seen[$0]++'; }
