# =============================================================================
#  Settings for 3.PreprocessingRNAseq.sh and the scripts in helper_scripts/.
#  This file is read by the scripts, not run on its own. Edit the paths below once.
# =============================================================================

# ----------------------------- paths -----------------------------------------
# Shared references and indexes (built once by prep_00_build_indexes.slurm)
REF_BASE="/path/to/resources"                       # EDIT: folder for references, databases and indexes

# Host plant genome: whole-genome nucleotide FASTA (.fa/.fasta/.fna, or .gz); unmasked or
# soft-masked, never hard-masked. Tested with tomato SL4.0 (Ensembl Plants, toplevel):
HOST_FASTA="$REF_BASE/host/Solanum_lycopersicum_gca000188115v5cm.SL4.0.dna.toplevel.fa.gz"
# Optional extra host sequences added to the same index (space-separated FASTA files),
# e.g. chloroplast and mitochondrion (tomato: NC_007898, NC_035963); empty if not used
HOST_EXTRA_FASTA="$REF_BASE/host/organelles/tomato_organelles.fa"
HOST_INDEX="$REF_BASE/host/bowtie2/host_index"       # bowtie2 index prefix (built by prep_00)

# rRNA database for SortMeRNA (uncompressed FASTA from the SortMeRNA database release)
SORTMERNA_DB="$REF_BASE/sortmernaDB/smr_v6.0.2_default_db.fasta"
SORTMERNA_IDX="$REF_BASE/sortmernaDB/sortmerna_index"  # index folder (built by prep_00)

# Temporary files are written to the compute node's local disk:
#   $LOCALSCRATCH/$USER/$SLURM_JOB_ID   (created and removed by each job; see make_local_tmp)

# ----------------------------- modules ---------------------------------------
MODULE_FASTP="fastp/0.24.1"
MODULE_MULTIQC="multiqc/1.35"
MODULE_SORTMERNA="sortmerna/7.0.0"
MODULE_BOWTIE2="bowtie/2.5.4"      # provides bowtie2 and bowtie2-build
MODULE_SAMTOOLS="samtools/1.25"

# ----------------------------- parameters ------------------------------------
MIN_LEN=50                         # fastp: drop reads shorter than this after trimming
FASTP_EXTRA="--trim_poly_g"        # extra fastp options (poly-G tails from NovaSeq/NextSeq)
KEEP_INTERMEDIATE=0                # 1 = keep trimmed and non-rRNA reads; 0 = keep only the final clean reads
MAX_PARALLEL=10                    # samples processed at the same time (array throttle)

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
need()       { command -v "$1" >/dev/null 2>&1 || die "'$1' not found (check the module name in prep_config.sh)"; }

DECOMP="gzip -dc"
command -v pigz >/dev/null 2>&1 && DECOMP="pigz -dc -p 4"
count_reads() { echo $(( $($DECOMP "$1" | wc -l) / 4 )); }   # reads in a FASTQ(.gz)

# Temporary folder on the compute node's local disk, removed when the job ends
# (also after a failure). Only works inside a SLURM job on a compute node.
make_local_tmp() {
  [[ -n "${SLURM_JOB_ID:-}" ]] || die "This step must run as a SLURM job on a compute node (submit it with sbatch)"
  [[ -n "${LOCALSCRATCH:-}" && -d "${LOCALSCRATCH:-}" ]] || die "LOCALSCRATCH is not available on node $(hostname)"
  MYLOCALSCRATCH="$LOCALSCRATCH/${USER:-$(id -un)}/$SLURM_JOB_ID"
  mkdir -p "$MYLOCALSCRATCH" || die "Cannot create $MYLOCALSCRATCH"
  trap 'rm -rf "$MYLOCALSCRATCH"' EXIT
  log "Local temporary folder: $MYLOCALSCRATCH ($(df -Ph "$MYLOCALSCRATCH" | awk 'NR == 2 { print $4 }') free)"
}
free_kb() { df -Pk "$1" | awk 'NR == 2 { print $4 }'; }

# Stop early if the paths were not filled in, or input files of the index build are missing
check_prep_paths() {
  [[ "$REF_BASE" != /path/to* ]] || die "REF_BASE is still the placeholder '$REF_BASE'. Edit helper_scripts/prep_config.sh."
}
check_index_inputs() {
  local f
  [[ -s "$HOST_FASTA" ]]   || die "HOST_FASTA not found: $HOST_FASTA (edit helper_scripts/prep_config.sh)"
  for f in $HOST_EXTRA_FASTA; do [[ -s "$f" ]] || die "HOST_EXTRA_FASTA file not found: $f"; done
  [[ -s "$SORTMERNA_DB" ]] || die "SORTMERNA_DB not found: $SORTMERNA_DB (must be an uncompressed FASTA)"
}

host_index_ready()      { [[ -s "$HOST_INDEX.1.bt2" || -s "$HOST_INDEX.1.bt2l" ]]; }
sortmerna_index_ready() { [[ -d "$SORTMERNA_IDX" ]] && [[ -n "$(ls -A "$SORTMERNA_IDX" 2>/dev/null)" ]]; }
