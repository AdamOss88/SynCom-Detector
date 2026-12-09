# SynCom detection in plant-associated microbiomes

A pipeline that detects and quantifies the members of a bacterial synthetic community
(SynCom) in metatranscriptomic RNA-seq data from plant-associated microbiomes, such as
rhizosphere, root or phyllosphere samples. It is designed to run on a high-performance
computing (HPC) cluster: every step is submitted as SLURM jobs, samples are processed in
parallel as job arrays, software is loaded through environment modules (or a container),
and temporary files are kept on the compute nodes' local scratch.

The SynCom genomes and the host plant genome are set in configuration files, so the pipeline applies to any SynCom with sequenced members and any
host plant. It was developed and tested within the EU project **MicroSOS** (*Plants crying
for microbial help in a changing world*, Grant Agreement No. 101130685) on tomato
experiments with an eleven-member bacterial SynCom.

The pipeline answers two questions for every sample:

1. **Is a SynCom strain present and active?** Genome-level detection, judged against
   samples that did not receive the SynCom.
2. **Which of its genes are expressed?** Gene-level read counts, ready for
   differential expression analysis.

---

## Contents

- [How it works](#how-it-works)
- [Repository layout](#repository-layout)
- [Requirements](#requirements)
- [Input data](#input-data)
- [Configuration](#configuration)
- [Usage](#usage)
- [Output](#output)
- [Parameters](#parameters)
- [Design decisions and limitations](#design-decisions-and-limitations)
- [Troubleshooting](#troubleshooting)
- [Software references](#software-references)

---

## How it works

```mermaid
flowchart LR
  subgraph REF["Reference preparation (once)"]
    R1["SynCom genomes<br/>(FASTA)"] --> R2["Genome QC<br/>CheckM2 + skani"] --> R3["Annotation<br/>Bakta"] --> R4["Combined<br/>SynCom reference"] --> R5["Index<br/>bowtie2-build"]
  end
  subgraph PRE["Preprocessing (per sample)"]
    IN["Raw reads<br/>FASTQ"] --> P1["Trimming & QC<br/>fastp"] --> P2["rRNA removal<br/>SortMeRNA"] --> P3["Host removal<br/>Bowtie2 vs plant genome"]
  end
  P3 -->|clean reads| M4["Competitive mapping<br/>Bowtie2 + samtools"]
  R5 --> M4
  M4 --> M5["Genome-level counts<br/>CoverM"]
  M4 --> M6["Gene-level counts<br/>featureCounts"]
  M5 --> D["Detection calls<br/>SynCom+ vs SynCom− background"]
  M6 --> D
```

| Step | Script | What it does |
|---|---|---|
| 1 | `1.SynComReference.slurm` | Quality check, annotation and indexing of the SynCom genomes (run once) |
| 2 | `2.SummarizeSamples.sh` | Checks the raw data, builds the sample sheet, creates the working folders |
| 3 | `3.PreprocessingRNAseq.sh` | Trimming, rRNA removal and host-plant read removal, one job per sample |
| 4 | `4.MappingRNAseq.sh` | Competitive mapping to the SynCom genomes, genome- and gene-level counts, summary tables |
| 5 | `5.SynComDetection.sh` | Detection calls only (seconds, login node), e.g. after editing the metadata or thresholds |

**Core idea.** Each sample's clean reads are mapped **competitively** to one reference
that contains all SynCom genomes, so every read goes to its best-matching strain. Strict
filters on read identity and mapping quality then keep only reads that clearly belong to
one SynCom strain. Signal in SynCom+ samples is compared against the background measured
in SynCom− samples, which come from the same soil but never received the SynCom.

---

## Repository layout

```
.
├── README.md
├── 1.SynComReference.slurm            # step 1: SynCom reference (run once)
├── 2.SummarizeSamples.sh              # step 2: data check, sample sheet, folders
├── 3.PreprocessingRNAseq.sh           # step 3: entry point, run with bash
├── 4.MappingRNAseq.sh                 # step 4: entry point, run with bash
├── 5.SynComDetection.sh               # step 5: detection calls only
├── examples/
│   ├── strains.tsv                    # key table of the MicroSOS SynCom (input of step 1)
│   └── sample_metadata_example.tsv    # format of the SynCom+/- table (steps 4-5)
├── .gitignore                         # keeps logs, reads, BAMs, indexes and results out of git
└── helper_scripts/
    ├── prep_config.sh                 # settings for step 3: edit once
    ├── prep_00_build_indexes.slurm    # host plant + rRNA indexes (submitted automatically)
    ├── prep_01_reads.slurm            # one sample: fastp -> SortMeRNA -> host removal
    ├── prep_02_report.slurm           # read-count table + MultiQC
    ├── map_config.sh                  # settings for steps 4-5: edit once
    ├── map_00_build_index.slurm       # SynCom bowtie2 index if missing (submitted automatically)
    ├── map_01_sample.slurm            # one sample: mapping + CoverM
    ├── map_02_summary.slurm           # featureCounts, tables, detection calls, MultiQC
    └── detection_calls.sh             # detection rule (shared by steps 4 and 5)
```

All module versions and parameters are pre-filled with the values the pipeline was
tested with. Only the paths must be set before the first run (see [Configuration](#configuration)).

---

## Requirements

### Computing environment

- Linux HPC cluster with the **SLURM** scheduler and a **module system** (Lmod or Environment Modules)
- Node-local scratch space exposed as `$LOCALSCRATCH`. Temporary files are written to
  `$LOCALSCRATCH/$USER/$SLURM_JOB_ID` and removed when each job ends.
- Internet access on the login node, for the one-time download of the CoverM container image
- Bash ≥ 4.4 and standard Unix tools (`awk`, `gzip`, `sed`, `sort`, `curl`); `pigz` is used if available

The pipeline was developed and tested on the **Picasso** cluster (Universidad de Málaga).
All SLURM scripts contain `#SBATCH --constraint=cal`, which selects the node type on that
cluster. Remove or adapt this line on other clusters.

### Software (tested versions)

| Tool | Used for | Tested version | How it is loaded |
|---|---|---|---|
| CheckM2 | genome completeness/contamination | 1.1.0 | `module load checkm2/1.1.0` |
| skani | pairwise ANI between genomes | from GTDB-Tk 2.7.2 | `module load gtdb-tk/2.7.2` |
| Bakta | genome annotation | 1.11.3 | `module load bakta/1.11.3` |
| fastp | trimming and read QC | 0.24.1 | `module load fastp/0.24.1` |
| SortMeRNA | rRNA removal | 7.0.0 | `module load sortmerna/7.0.0` |
| Bowtie2 | host removal, mapping, indexes | 2.5.4 | `module load bowtie/2.5.4` |
| SAMtools | BAM conversion, sorting, filtering | 1.25 | `module load samtools/1.25` |
| CoverM | genome-level read counts and coverage | 0.7.0 | Apptainer image from `quay.io/biocontainers/coverm` |
| featureCounts (Subread) | gene-level read counts | 2.1.1 | `module load subread/2.1.1` |
| MultiQC | QC reports | 1.35 | `module load multiqc/1.35` |
| Apptainer | runs the CoverM image | 1.5.3 | `module load apptainer/1.5.3` |

Module names are set in the configuration files. Adapt them to the names on your cluster
(`module avail <tool>`).

### Databases and reference files

| File | Source | Notes |
|---|---|---|
| SynCom genomes | NCBI / ENA (nucleotide FASTA) | one file per strain, named by its label (see below) |
| Host plant genome | whole-genome nucleotide FASTA of the host; tested with tomato SL4.0 (Heinz 1706) from Ensembl Plants: `Solanum_lycopersicum_gca000188115v5cm.SL4.0.dna.toplevel.fa.gz` | use the **unmasked** (`dna`) or soft-masked (`dna_sm`) *toplevel* file, never the hard-masked `dna_rm` |
| Host organelles | chloroplast and mitochondrion of the host; for tomato NCBI NC_007898 and NC_035963 | optional extra host sequences |
| rRNA database | SortMeRNA release: `smr_v6.0.2_default_db.fasta` (SILVA + Rfam rRNA) | must be **uncompressed** |
| Bakta database | configured by the Bakta module | |
| CheckM2 database | configured by the CheckM2 module | |

Download the organelle genomes on the login node (tomato example):

```bash
wget -O tomato_organelles.fa \
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007898,NC_035963&rettype=fasta&retmode=text"
```

---

## Input data

### SynCom genomes and key table

All genomes go in one folder, each file named by the strain's **label**
(`BV.fna`, `PP.fasta`, `PaP.fa`; `.gz` is accepted). The key table (`strains.tsv`,
tab-separated, one header row) links labels to strains. Only the first four columns are used:

| label | genus | species | strain | aliases | accession | status |
|---|---|---|---|---|---|---|
| BV | Bacillus | velezensis subsp. plantarum | FZB42 | DSM 23117 | ENA: GCA_000015785 | Complete |
| PaP | Paraburkholderia,Burkholderia | phytofirmans | PsJN | | ENA: GCA_000020125 | Complete |

Labels without a genome file are skipped with a warning. When the genus column holds
several names separated by commas, the first one is used.

### Raw RNA-seq data

One folder per experiment, with a `raw_data/` folder containing one folder per sample:

```
PST-SAL/
└── raw_data/
    ├── BS_I_noS_1/
    │   ├── BS_I_noS_1_..._L1_1.fq.gz
    │   ├── BS_I_noS_1_..._L1_2.fq.gz
    │   ├── BS_I_noS_1_..._L2_1.fq.gz
    │   ├── BS_I_noS_1_..._L2_2.fq.gz
    │   └── MD5.txt            (optional, checked in deep mode)
    └── ...
```

Paired-end reads; read 1 and read 2 are recognised from the file-name endings
`_1`/`_2`, `_R1`/`_R2` or `_R1_001`/`_R2_001`. Lanes (`_L1`, `_L2`) are processed
separately and merged after trimming.

### Sample metadata (for detection calls)

`<experiment>/00_sample_info/sample_metadata.tsv`, tab-separated. It needs a `sample`
column and a `syncom` column (`+` or `-`; `yes`/`no`, `SC+`/`SC-` and `1`/`0` are also
accepted). Any further columns are allowed and ignored. A template listing all samples is
written by step 4 (`sample_metadata_template.tsv`).

```
sample	syncom	stress	replicate
BS_I_noS_1	-	salt	1
BS_I_S_1	+	salt	1
```

---

## Configuration

Paths are marked `/path/to/...` in the scripts; the pipeline stops with a message naming the
setting if one is left unchanged. Set them once:

| File | Settings to edit |
|---|---|
| `1.SynComReference.slurm` | `GENOME_DIR`, `KEY_TSV`, `OUT_DIR` |
| `helper_scripts/prep_config.sh` | `REF_BASE`, and the file names in `HOST_FASTA`, `HOST_EXTRA_FASTA`, `SORTMERNA_DB` if they differ |
| `helper_scripts/map_config.sh` | `SYNCOM_DIR` (= `OUT_DIR` of step 1), `COVERM_SIF` |

On another cluster, also check:

- the module names (`MODULE_*` in the three files above), with `module avail <tool>`;
- the `#SBATCH --constraint=cal` line in every SLURM script (specific to the Picasso cluster);
- the `#SBATCH` resource requests (see [Job resources](#job-resources-sbatch-headers)).

Absolute paths are recommended. Relative paths are read from the folder `sbatch` is run from.

---

## Usage

All commands are run on the **login node**. The scripts submit their own SLURM jobs and
write logs to `logs/` in the folder that contains the scripts. Each step skips work that
has already finished, so re-running a script after a failure only redoes what is missing.

### Step 1: SynCom reference (once)

Set `GENOME_DIR`, `KEY_TSV` and `OUT_DIR` in the settings section of the script
(`examples/strains.tsv` shows the key table format), then:

```bash
mkdir -p logs
sbatch 1.SynComReference.slurm       # all steps (1-7)
sbatch 1.SynComReference.slurm 5     # resume from step 5 (Bakta)
sbatch 1.SynComReference.slurm 7 7   # only step 7 (index)
```

Internal steps: 1 parse key table · 2 standardise FASTA and contig names · 3 CheckM2 ·
4 skani ANI · 5 Bakta · 6 combined reference · 7 Bowtie2 index.
Check `OUT_DIR/02_qc/warnings.txt` afterwards.

### Step 2: Data check and sample sheet

```bash
bash 2.SummarizeSamples.sh /path/to/PST-SAL             # quick check (minutes)
sbatch 2.SummarizeSamples.sh --deep /path/to/PST-SAL    # + read counts and MD5 (reads all data)
```

`00_sample_info/problems.txt` should be empty before you continue.

### Step 3: Preprocessing

Edit `helper_scripts/prep_config.sh` once (reference paths). Then:

```bash
bash 3.PreprocessingRNAseq.sh /path/to/PST-SAL --test    # first sample only
bash 3.PreprocessingRNAseq.sh /path/to/PST-SAL           # all samples
```

The first run also submits the index build (host genome + rRNA, about 1–3 h for tomato);
the samples wait for it automatically.

### Step 4: Mapping, genome- and gene-level counts

Edit `helper_scripts/map_config.sh` once (SynCom reference folder, module names,
`STRANDEDNESS`). Then:

```bash
bash 4.MappingRNAseq.sh /path/to/PST-SAL --test          # first sample only
bash 4.MappingRNAseq.sh /path/to/PST-SAL                 # all preprocessed samples
```

Only samples whose preprocessing has finished are mapped, so this can start while step 3
is still running. Run it again later for the rest. The first run downloads the CoverM
container image.

### Step 5: Detection calls

After filling in `00_sample_info/sample_metadata.tsv`:

```bash
bash 5.SynComDetection.sh /path/to/PST-SAL                          # default thresholds
bash 5.SynComDetection.sh /path/to/PST-SAL --fold 5 --min-genes 20  # other thresholds
```

If `sample_metadata.tsv` already exists when step 4 finishes, the calls are made there too.

### Monitoring

```bash
squeue -u $USER
sacct -j <jobid> --format=JobID,State,ExitCode,Elapsed,MaxRSS
tail -f logs/<job name>_<jobid>.out
```

---

## Output

### SynCom reference (`OUT_DIR` of step 1)

| Path | Content |
|---|---|
| `02_qc/warnings.txt` | missing genomes, low completeness/high contamination, near-identical genome pairs |
| `02_qc/checkm2/quality_report.tsv`, `02_qc/skani_syncom_pairs.tsv` | full QC results |
| `04_reference/syncom_reference.fna` | all SynCom genomes, contigs renamed `<LABEL>_c0001` … |
| `04_reference/genome_definition.tsv` | genome ↔ contig table (used by CoverM) |
| `04_reference/syncom_annotation.gff3` | merged Bakta annotation (used by featureCounts) |
| `04_reference/genome_metadata.tsv` | size, contigs, GC, completeness, contamination per strain |
| `04_reference/contig_map.tsv` | new ↔ original contig names |
| `05_index/syncom_reference.*.bt2` | Bowtie2 index |

### Per experiment (e.g. `PST-SAL/`)

```
PST-SAL/
├── raw_data/                 untouched
├── 00_sample_info/           sample sheet, summaries, metadata, MultiQC reports
├── 01_fastp/<sample>/        fastp reports per lane
├── 02_sortmerna/<sample>/    SortMeRNA logs
├── 03_host_removal/<sample>/ clean reads (<sample>_clean_R1/R2.fq.gz), read counts
├── 04_mapping/<sample>/      sorted BAM + index, Bowtie2 log, flagstat, idxstats
├── 05_coverm/                genome-level tables and detection calls
└── 06_featurecounts/         gene-level tables
```

**High-level summaries**

| File | Content |
|---|---|
| `00_sample_info/sample_summary.tsv`, `problems.txt` | raw data check |
| `00_sample_info/preprocessing_summary.tsv` | read pairs per sample: raw → trimmed → non-rRNA → clean, % rRNA, % host |
| `00_sample_info/multiqc_preprocessing/preprocessing_multiqc.html` | QC of fastp, SortMeRNA, host removal |
| `00_sample_info/multiqc_mapping/mapping_multiqc.html` | mapping rates, featureCounts assignment |
| `05_coverm/syncom_detection.tsv` | **per sample and strain: signal, background, fold, % genes, call** |
| `05_coverm/genome_level.tsv` | per sample and strain: reads, reads per million, RPKM, covered fraction, % genes detected |
| `05_coverm/genome_reads_per_million.tsv` | strain × sample matrix of reads per million clean reads |
| `06_featurecounts/gene_counts.tsv` | read pairs per gene and sample, with genome (input for DESeq2 etc.) |
| `06_featurecounts/genes_detected.tsv` | genes with ≥ `GENE_MIN_READS` read pairs per strain and sample |

Columns of `syncom_detection.tsv`:

| Column | Meaning |
|---|---|
| `reads_per_million` | reads on the strain per million clean reads of the sample |
| `background_rpm` | mean `reads_per_million` of the strain over the SynCom− samples |
| `fold_over_background` | (RPM + 0.1) / (background + 0.1) |
| `genes_detected_pct` | % of the strain's genes with ≥ `GENE_MIN_READS` read pairs |
| `call` | `detected` / `not_detected` (also given for SynCom− samples, where `detected` is a false positive) |

---

## Parameters

### Step 1: `1.SynComReference.slurm`

| Parameter | Default | Meaning |
|---|---|---|
| `MIN_COMPLETENESS` | 90 | CheckM2 warning when a genome is less complete (%) |
| `MAX_CONTAMINATION` | 5 | CheckM2 warning when a genome is more contaminated (%) |
| `ANI_WARN` | 95 | warning when two SynCom genomes share at least this ANI (%) |
| `BUILD_STROBEALIGN` | 0 | 1 = also build a strobealign index |

### Step 3: `helper_scripts/prep_config.sh`

| Parameter | Default | Meaning |
|---|---|---|
| `HOST_FASTA` | – | host plant genome FASTA (`.gz` accepted) |
| `HOST_EXTRA_FASTA` | empty | extra host sequences (e.g. organelles), space-separated |
| `SORTMERNA_DB` | – | rRNA reference FASTA (uncompressed) |
| `MIN_LEN` | 50 | fastp: reads shorter than this after trimming are dropped |
| `FASTP_EXTRA` | `--trim_poly_g` | extra fastp options (poly-G tails of two-colour chemistry) |
| `KEEP_INTERMEDIATE` | 0 | 1 = keep trimmed and non-rRNA reads; 0 = keep only clean reads |
| `MAX_PARALLEL` | 10 | samples processed at the same time |

Fixed choices in `prep_01_reads.slurm`: fastp `--detect_adapter_for_pe --correction`;
SortMeRNA `--paired_in --num_alignments 1` (a pair is removed if either mate is rRNA);
host removal keeps a pair only if **both** mates are unmapped (SAM flag 12).

### Steps 4–5: `helper_scripts/map_config.sh`

| Parameter | Default | Meaning |
|---|---|---|
| `MIN_IDENTITY` | 97 | CoverM: minimum read identity to the genome (%) |
| `MIN_ALIGNED` | 90 | CoverM: minimum aligned part of the read (%) |
| `MIN_MAPQ` | 10 | CoverM and featureCounts: reads with lower mapping quality (ambiguous between genomes) are ignored |
| `STRANDEDNESS` | 0 | featureCounts `-s`: 0 unstranded, 1 stranded, 2 reverse-stranded (dUTP libraries) |
| `GENE_MIN_READS` | 5 | read pairs for a gene to count as detected |
| `DETECT_FOLD` | 10 | minimum fold over the SynCom− background for a detection |
| `DETECT_MIN_GENE_PCT` | 25 | minimum % of the strain's genes detected |
| `MAX_PARALLEL` | 10 | samples mapped at the same time |
| `COVERM_SIF`, `COVERM_VERSION` | – | location and version of the CoverM image |
| `MODULE_SINGULARITY` | `apptainer/1.5.3` | module providing `apptainer`/`singularity`; empty if the command is available without a module |

Fixed choices: Bowtie2 end-to-end mode with `--no-unal`; featureCounts counts read pairs
on `CDS` features by `locus_tag`, with `-C` (pairs whose mates map to different contigs
are not counted) and `--primary`. CoverM reports every genome (`--min-covered-fraction 0`).

### Job resources (`#SBATCH` headers)

| Script | CPUs | Memory | Time |
|---|---|---|---|
| `1.SynComReference.slurm` | 16 | 64 GB | 5–12 h |
| `2.SummarizeSamples.sh --deep` | 8 | 8 GB | 12 h |
| `prep_00_build_indexes.slurm` | 16 | 64 GB | 12 h |
| `prep_01_reads.slurm` (per sample) | 16 | 48 GB | 12 h |
| `prep_02_report.slurm` | 2 | 8 GB | 2 h |
| `map_00_build_index.slurm` | 8 | 16 GB | 2 h |
| `map_01_sample.slurm` (per sample) | 16 | 32 GB | 12 h |
| `map_02_summary.slurm` | 8 | 16 GB | 4 h |

Use `sacct ... MaxRSS,Elapsed` after the `--test` runs to adjust these values.

---

## Design decisions and limitations

- **Competitive mapping.** All SynCom genomes are in one reference, so a read is only
  counted for a strain if that strain is its best match among all SynCom members.
- **Reads from native relatives.** Soil and plant microbiomes contain bacteria related to
  the SynCom strains. Their reads are kept out mainly by the 97% identity filter, which
  separates strains from most relatives at the species level. Reads from very close
  relatives, and from genes that are conserved across bacteria, can still pass.
- **SynCom− samples as the background.** Because of that remaining signal, detection is
  judged relative to the signal in SynCom− samples, not relative to zero. This control is
  essential: without SynCom− samples, no detection calls can be made.
- **Breadth as well as abundance.** A real population yields reads from many genes;
  spurious hits concentrate in a few conserved genes. The gene-breadth criterion
  (`DETECT_MIN_GENE_PCT`) depends on sequencing depth and should be interpreted with the
  read counts.
- **Thresholds are starting values.** The detection thresholds (10-fold, 25% of genes)
  are heuristics, not established standards. Inspect the SynCom− backgrounds and the
  false-positive counts, and adjust them with `5.SynComDetection.sh --fold/--min-genes`.
- **Closely related strains.** Reads in regions shared by highly similar strains
  (check `02_qc/skani_syncom_pairs.tsv`) are ambiguous and removed by the MAPQ filter, so
  their signal comes from the strain-specific parts of the genomes.

- **SortMeRNA versions.** The output file names for paired reads changed between versions;
  `prep_01_reads.slurm` accepts the common naming patterns and stops with a list of files
  if it finds none.


---

## Troubleshooting

| Message | Cause and solution |
|---|---|
| `grep: ...: Is a directory` / `cat: ...: Is a directory` at submission | Printed by the cluster's `sbatch` wrapper when a job receives a folder as argument; harmless, the job is submitted normally. |
| `The option --export is not supported` | The cluster's `sbatch` wrapper rejects `--export`; the scripts take steps and folders as positional arguments instead. |
| `LOCALSCRATCH is not available on node ...` | The job ran on a node without local scratch, or outside SLURM. Run the scripts through `sbatch` / the entry scripts. |
| Bakta cannot find its database | The script passes `BAKTA_DB` from the module (removing any quote marks stored in its value). If the module does not set `BAKTA_DB`, Bakta looks in its default location; set `BAKTA_DB` in the module or the job environment. |
| `Neither apptainer nor singularity found` | `MODULE_SINGULARITY` in `map_config.sh` does not match a module on this cluster; set it to the name shown by `module avail apptainer` (or leave it empty if `apptainer` works without a module). |
| `manifest unknown` when pulling CoverM | Biocontainers have no `latest` tag; `4.MappingRNAseq.sh` looks up the exact tag automatically. |
| `Could not identify the non-rRNA read-1 file` | Unknown SortMeRNA output naming; the error lists the files written, so the patterns in `prep_01_reads.slurm` can be adapted. |
| `Loading requirement: ...`, `[bam_sort_core] merging from 0 files ...` in `.err` logs | Normal status messages, not errors. Check `sacct` for `COMPLETED` and the `.out` log for `Finished <sample>`. |
| `syncom_detection.tsv` is missing | `00_sample_info/sample_metadata.tsv` does not exist yet; fill in the template (format: `examples/sample_metadata_example.tsv`) and run `5.SynComDetection.sh`. |
| `... is still the placeholder '/path/to/...'` | A path in the settings was not filled in; edit the file named in the message. |
| `The earlier index build (job N) has ended, but the index ... is still missing` | The index job failed, or built the index at another path. Check the job with `sacct` and its log, compare the index paths in the config, and run the entry script again. |
| Sample sequenced in two runs (e.g. a top-up on another flowcell) | Both runs are processed and merged. Files from different runs with the same lane number get different unit names in the sample sheet (e.g. `L1` and `ML150034392_L1`). Sample sheets made before this fix could give both runs the same unit; see the note below. |

To redo a single sample, delete its `.done` file (`03_host_removal/<sample>/.done` or
`04_mapping/<sample>/.done`) and run the entry script again.

**Samples sequenced in more than one run, processed before this fix.** If two runs of a
sample had the same lane number, older versions processed one run twice and left out the
other (all reads of the sample appear twice in the clean files). Find such samples with:

```bash
awk -F, 'NR > 1 { c[$1 " " $3]++ } END { for (k in c) if (c[k] > 1) print k }' <experiment>/00_sample_info/samplesheet.csv
```

Re-run `2.SummarizeSamples.sh`, delete the samples' folders in `01_fastp/`, `02_sortmerna/`,
`03_host_removal/` and `04_mapping/`, and run steps 3 and 4 again.

---

## Software references

All are peer-reviewed articles unless marked otherwise.

- **fastp**: Chen S, Zhou Y, Chen Y, Gu J (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34:i884–i890.
- **SortMeRNA**: Kopylova E, Noé L, Touzet H (2012). SortMeRNA: fast and accurate filtering of ribosomal RNAs in metatranscriptomic data. *Bioinformatics* 28:3211–3217.
- **SILVA**: Quast C et al. (2013). The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Research* 41:D590–D596.
- **Bowtie2**: Langmead B, Salzberg SL (2012). Fast gapped-read alignment with Bowtie 2. *Nature Methods* 9:357–359.
- **SAMtools**: Danecek P et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008.
- **CoverM**: Aroney STN et al. (2025). CoverM: read alignment statistics for metagenomics. *Bioinformatics* 41(4).
- **featureCounts**: Liao Y, Smyth GK, Shi W (2014). featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics* 30:923–930.
- **MultiQC**: Ewels P, Magnusson M, Lundin S, Käller M (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 32:3047–3048.
- **Bakta**: Schwengers O et al. (2021). Bakta: rapid and standardized annotation of bacterial genomes via alignment-free sequence identification. *Microbial Genomics* 7:000685.
- **CheckM2**: Chklovski A, Parks DH, Woodcroft BJ, Tyson GW (2023). CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality using machine learning. *Nature Methods* 20:1203–1212.
- **skani**: Shaw J, Yu YW (2023). Fast and robust metagenomic sequence comparison through sparse chaining with skani. *Nature Methods* 20:1661–1665.
- **Tomato genome SL4.0**: Hosmani PS et al. (2019). An improved de novo assembly and annotation of the tomato reference genome using single-molecule sequencing, Hi-C proximity ligation and optical maps. *bioRxiv* 767764 (preprint, not peer-reviewed).
- **Apptainer**: Kurtzer GM, Sochat V, Bauer MW (2017). Singularity: scientific containers for mobility of compute. *PLoS ONE* 12:e0177459.

---

## Acknowledgements

Developed within MicroSOS, funded by the European Union (Grant Agreement No. 101130685).
Views and opinions expressed are those of the author(s) only and do not necessarily
reflect those of the European Union or the Research Executive Agency.
