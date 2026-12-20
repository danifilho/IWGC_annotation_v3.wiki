# Figuring out: *Amaranthus palmeri* with BRAKER4

[← Figuring out](Figuring-Out)

Re-annotation of *Amaranthus palmeri* (species code **AmaPa**) with **BRAKER4**, using Illumina RNA-seq, PacBio Iso-Seq and proteins. This page records what was tried, why, the exact commands, where the files are, and the results.

**Status (2026-11-23)**
- **Final version:** `Weed_lab/Amaranthus/AmaPa_v3/` (was `AmaPa_v3_final/`, now a link): Run 2 + UTRs + 671 Helixer genes (25,364 genes, 73.8 % of mRNAs with both UTRs, BUSCO 98.8 %). Column 2 of each line says `BRAKER4` or `Helixer`.
- **Delivered earlier:** `AmaPa.v3.gff3` from **Run 1** (Illumina + proteins), in `Weed_lab/Amaranthus/AmaPa_v3_braker4_out/`.
- **Done:** **Run 2** (Illumina + Iso-Seq + proteins, new EDTA mask). It is the first end-to-end run of the v3 Snakefile. In `Weed_lab/Amaranthus/AmaPa_v3_braker4_isoseq_out/`.
- **Pipeline:** `main` (`4c02be0`) runs EDTA → bedtools soft-mask → BRAKER4, with Iso-Seq optional (dual mode) → IWGC GFF3 → BUSCO.

---

## Results at a glance

| | v1 (MAKER, `AmaPa_v01.0`) | v3 Run 1 (Illumina) | v3 Run 2 (Illumina + Iso-Seq) |
|---|---|---|---|
| Protein-coding genes / mRNAs | 24,873 / 24,873 | 24,442 / 29,665 | 24,693 / 29,353 |
| BUSCO C, `embryophyta_odb12` (genome: 98.8 %) | not run yet | 98.7 % | 98.7 % |
| mRNAs with 5′ **and** 3′ UTR | 55.4 % | 52.6 % ¹ | **63.7 %** ¹ |
| Genes with a 5′ + 3′ UTR mRNA | 55.4 % | 58.1 % ¹ | **70.2 %** ¹ |
| Run time | | 11 h 40 min (BRAKER4 only) | ~26 h end-to-end (EDTA 14 h 44 min + BRAKER4 11 h 14 min) |

¹ From BRAKER4's `braker_utr.gtf`, without its artefacts. The v3 GFF3 has no UTRs yet ([UTRs](#test-9-utrs-from-braker4)).

---

## Contents

| Part | Tests | Result | Decision |
|---|---|---|---|
| **[Setup](#setup)** | | | |
| **[1. Evidence](#1-evidence)** | [1](#test-1-read-qc-and-trimming) Read QC and trimming | Nextera adapter in 20–70 % of reads; 968.3 M → 676.3 M pairs (69.8 %). The losses are adapter dimers. | Trim with fastp before any alignment. |
| | [8](#test-8-pre-processing-script) Pre-processing script | Identical to the manual trimming. | Trimming stays out of the Snakefile. |
| | [2](#test-2-alignment-braker4-built-in-vs-manual-hisat2) BRAKER4 vs manual HISAT2 | Practically identical: properly paired equal to 0.01 %. Manual costs 50 % more CPU. | Use BRAKER4's built-in alignment. |
| | [12](#test-12-iso-seq-lima--isoseq-refine) Iso-Seq: lima + refine | With the AmaPa barcode, 4.02 M FLNC (87.9 %). The PhaMi primer file keeps 1.7 %. | `AmaPa.flnc.bam`. Barcode to be confirmed by Corteva. |
| **[2. Repeat masking](#2-repeat-masking)** | [3](#test-3-soft-masking-with-edta) Soft-masking with EDTA | `MAKER.masked` is hard-masked. bedtools soft-mask from `TEanno.gff3`: 46.6 % lowercase. | bedtools `maskfasta -soft`. |
| | [7](#test-7-edta-rule-of-the-snakefile) EDTA rule | Chr17A: 26 min, 1.2 GB, 22 % TE. | EDTA replaces RepeatModeler/RepeatMasker. |
| | [11](#test-11-old-vs-new-edta-masking) Old vs new EDTA | 97 % of masked bases are shared. The gap BUSCOs are masked identically. | The new EDTA is not expected to change BUSCO. |
| **[3. Annotation runs](#3-annotation-runs)** | [4](#test-4-run-1-braker4-illumina--proteins) Run 1: Illumina + proteins | 11 h 40 min; 24,442 genes; BUSCO 98.7 %. | First AmaPa v3 annotation. |
| | [5](#test-5-iwgc-format-of-run-1-and-the-phase-bug) IWGC format + phase bug | `AmaPa.v3.gff3`; CDS-phase bug fixed. | Fixed in `finalize_gff3.py` (also affects *P. minor*). |
| | [6](#test-6-braker4-inside-the-v3-snakefile) BRAKER4 in the Snakefile | Same BRAKER4 inputs as Run 1; dry-runs OK. | Merged into `main`. |
| | [13](#test-13-run-2-end-to-end-snakefile-edta--braker4-dual) Run 2: end-to-end, dual | ~26 h; 24,693 genes; BUSCO 98.7 %. | The Snakefile works end-to-end with Iso-Seq. |
| **[4. Quality](#4-quality-of-the-annotation)** | [10](#test-10-busco-gap-how-far-is-99-) BUSCO gap to 99 % | 9 BUSCOs are complete in the genome but not in the annotation; only 3 lie outside BRAKER genes. | Non-overlapping additions reach 98.8 % at most. |
| | [9](#test-9-utrs-from-braker4) UTRs (+ v1 comparison) | Both UTRs: v1 55.4 %, Run 1 52.6 %, Run 2 63.7 % of mRNAs. | Use Iso-Seq. `add_utrs` option implemented ([Helixer H5](Figuring-Out-Helixer#h5-utrs-from-braker-and-helixer-labelled-by-source)). |

Also: [Where everything is](#where-everything-is) · [Open items](#open-items-and-next-steps) · [Log](#log)

---

## Where everything is

Work is done in **scratch** (`$A`). `Weed_lab` holds the inputs and, once checked, the deliverables.

**Inputs:** `/mnt/research/Weed_lab/Amaranthus/`. Inside containers use the real path **`/mnt/ufs18/rs-028/Weed_lab/Amaranthus/`**.

| File / folder | Content |
|---|---|
| `Amaranthus_palmeri.reference.genome.fasta` | 384.1 Mb, 18 sequences (`Chr01A`–`Chr17A`, `Chr00A`), 5 % N. **Not masked.** |
| `illumina_data/` | 72 GB. 21 libraries `AZ7650001`–`AZ7650021`, each with `-pairsR1.fq.gz`, `-pairsR2.fq.gz` and `-singles.fq.gz`. Read names look like `@AZ7650001:0` (no `/1` `/2`); HISAT2 pairs reads by file position, so this is fine. |
| `isoseq_data/` | 4.6 GB. `Amaranthus_palmeri_AP351_IsoSeq_m64371e_230311_195251.ccs.bam` + `.pbi` (raw CCS) |
| `EDTA_out/` | EDTA TE annotation. The first run (2026-10-24) was replaced by a re-run on 2026-10-27. |
| `AmaPa_v1/` (was `AmaPa_maker_out/`) | v1 MAKER annotation `AmaPa_v01.0.gff`: 26,353 genes, of which 24,873 protein-coding and 1,480 tRNA. Also proteins and CDS. |

**Deliverables in Weed_lab** (each with `README.md` + `md5sums.txt`):

`Weed_lab/Amaranthus/intermediate/AmaPa_v3_run1_braker4_illumina/` (Run 1, 556 MB; was `AmaPa_v3_braker4_out/`):

| Folder | Content |
|---|---|
| `annotation/` | **`AmaPa.v3.gff3`**, `AmaPa.v3.proteins.fa`, `AmaPa.v3.cds.fa`, `AmaPa.v3.longest.proteins.fa`, `AmaPa.v3.stats.txt`, `AmaPa.v3.excluded_internal_stop.txt` |
| `busco/` | BUSCO of the final proteins (+ run archive), of the genome, BRAKER4's BUSCO of its raw proteins, compleasm of the genome |
| `braker4_raw/` | BRAKER4 `output/AmaPa/results` (incl. `braker_utr.gtf`, `hintsfile.gff`, `braker_report.html`, `quality_control/`) |
| `augustus_model/AmaPa/` | trained AUGUSTUS parameters |
| `genome/` | the soft-masked genome used (first EDTA) |
| `analyses/` | test 10 (`busco_gap/`: `cmp.tsv`, `loci.txt`, both `full_table.tsv`) and test 11 (`edta_old_vs_new/`: scripts + outputs), with a `README.md` |
| `reports/` | `trimming_summary.tsv` (21 libraries), MultiQC raw/trimmed, fastp JSON, alignment test A vs B |
| `run_config/` | v3 `config.yaml`, BRAKER4 `samples.csv` + `config.ini` + profile, submit scripts, orchestrator log |

`Weed_lab/Amaranthus/AmaPa_v3/` (**final AmaPa v3**, 2026-11-23; named `AmaPa_v3_final/` until 2026-12-20): BRAKER4 Run 2 with `add_utrs: true` and `helixer: true` (pipeline `444231e`; [Helixer H4/H5](Figuring-Out-Helixer)).

| Folder | Content |
|---|---|
| `structural/` | **`AmaPa.v3.gff3`** with UTRs (gene, mRNA, exon, CDS, five_prime_UTR, three_prime_UTR), proteins, CDS, longest proteins, `stats.txt`, `utr_summary.tsv` |
| `busco/` | BUSCO summary + run archive |
| `helixer/` | raw Helixer GFF3, the 671 added genes, TSEBRA settings |
| `functional/` | functional GFF3 and TSV (test 14), raw tool outputs |
| `run_config/` | config, submit script, logs |

- BRAKER4 models identical to Run 2 (same CDS and proteins); gene IDs renumbered because the Helixer genes are now in the counter. `braker_id=` gives the BRAKER or Helixer ID.

`Weed_lab/Amaranthus/intermediate/AmaPa_v3_run2_braker4_isoseq/` (Run 2, test 13, 407 MB, was `AmaPa_v3_braker4_isoseq_out/`; GFF3 **without UTRs**, the BRAKER4 run the final version is built from): same layout as Run 1 (`annotation/`, `busco/`, `braker4_raw/`, `augustus_model/`, `genome/`, `run_config/`), plus:

| Folder | Content |
|---|---|
| `genome/` | the soft-masked genome used (EDTA run by the Snakefile) |
| `edta/` | this run's EDTA `TEanno.gff3`, `TEanno.sum`, `TElib.fa`, `intact.gff3` |
| `analyses/utr_vs_v1/` | `utr_stats.py` + `utr_stats.tsv` (test 9) |
| `analyses/run1_vs_run2/` | `compare_models.py` + `compare_models.tsv`, `busco_status_changes.tsv` (test 13) |
| `run_config/logs/` | EDTA, BRAKER4, minimap2 and orchestrator logs |

`Weed_lab/Amaranthus/evidence/AmaPa_isoseq_flnc/` (test 12, 4.1 GB):

| File / folder | Content |
|---|---|
| `AmaPa.flnc.bam` (+ `.pbi`) | 4,021,352 FLNC reads with poly-A: the Iso-Seq input of Run 2 |
| `lima/`, `refine/` | lima summary + counts, refine filter summary |
| `run_config/` | `primers_AmaPa.fasta`, `lima_refine.sb`, job log |

**Scratch** (`$A` = `/mnt/gs21/scratch/dasilvaf/IWGC_annotation/Amaranthus/`):

| What | Path |
|---|---|
| BRAKER4 clone / environment / variables | `$A/BRAKER4` (commit `6a5ee16`) / `$A/envs/braker4` / `$A/braker4_env.sh` |
| Lab SLURM profile for BRAKER4 | `$A/BRAKER4/profiles/weedlab_slurm/config.yaml` |
| Container images | `$A/singularity_images/` (cache in `$A/singularity_cache`) |
| OrthoDB proteins | `$A/proteins/Viridiplantae.fa` |
| Test 1: QC and trimmed reads | `$A/qc_trim/` |
| Test 2: alignments | `$A/test_A_builtin_hisat2/`, `$A/test_B_manual_hisat2/`, report in `$A/reports/` |
| Test 3: soft-masked genomes | `$A/genome/` |
| Test 4: Run 1 | `$A/run1_illumina_builtin/` |
| Tests 5–6: v3 pipeline workdir with Run 1 | `$A/v3_structural/` |
| Test 7: EDTA rule test | `$A/edta_test/` |
| Test 8: pre-processing test | `$A/preprocessing_test/` |
| Test 9: UTR statistics | `$A/utr_compare/` (`utr_stats.py`, `utr_stats.tsv`) |
| Test 10: BUSCO gap | `$A/busco_gap/` |
| Test 11: EDTA comparison | `$A/edta_compare/` |
| Test 12: Iso-Seq | `$A/isoseq/` (`full/AmaPa.flnc.bam`) |
| Test 13: Run 2 | `$A/v3_structural_run2/` (`final_outputs/`, `busco_outputs/`, `braker4_run/output/AmaPa/results/`) |

---

## Setup

### Why scratch, and the caches

Home (`/mnt/home`) is full (110 G of 110 G), so every cache was moved to scratch. `braker4_env.sh` sets:

```bash
export A=/mnt/gs21/scratch/dasilvaf/IWGC_annotation/Amaranthus
export SINGULARITY_CACHEDIR=$A/singularity_cache   APPTAINER_CACHEDIR=$A/singularity_cache
export SINGULARITY_TMPDIR=$A/singularity_tmp       APPTAINER_TMPDIR=$A/singularity_tmp
export TMPDIR=$A/tmp
export PIP_CACHE_DIR=$A/cache/pip  CONDA_PKGS_DIRS=$A/cache/conda_pkgs  XDG_CACHE_HOME=$A/cache/xdg
export PATH=$A/envs/braker4/bin:$HOME/miniforge3/bin:$PATH
export PYTHONNOUSERSITE=1                                   # do not load packages from ~/.local
export PIP_CONFIG_FILE=/dev/null PIP_KEYRING_PROVIDER=disabled
```

### Installing BRAKER4

BRAKER4 is a **Snakemake workflow**.
- Every bioinformatics tool runs inside its own container (`teambraker/braker3:v3.1.1`, minimap2, BUSCO, AGAT, …), and Singularity pulls them on the first run.
- **There is no single all-in-one BRAKER4 image.**
- Only Snakemake and its SLURM plugin are installed on the host.

```bash
git clone https://github.com/Gaius-Augustus/BRAKER4.git $A/BRAKER4
conda create -p $A/envs/braker4 python=3.11 pip -y
source $A/braker4_env.sh
pip install snakemake==8.18.2 snakemake-executor-plugin-slurm==2.6.0
```

Result: snakemake 8.18.2 (8.27.1 is what is now in the environment), slurm plugin 2.6.0, pandas 2.3.3. `pip check` reports no broken requirements.

| Problem | Cause | Fix |
|---|---|---|
| `pip install` hangs for 30+ min with no output | pip waits on the system **keyring** | `PIP_KEYRING_PROVIDER=disabled` |
| pip tries `pypi.ngc.nvidia.com` | user pip config has an NVIDIA `extra-index-url` | `PIP_CONFIG_FILE=/dev/null` |
| `import pandas` fails (missing `pytz`/`dateutil`) | python picks up an old pandas from `~/.local` | `PYTHONNOUSERSITE=1` |
| `ResolutionImpossible` on `pip install -r requirements.txt` | BRAKER4's `requirements.txt` pins `pandas==2.0.2`, but `snakemake-executor-plugin-slurm==2.6.0` (same file) does not accept it | install snakemake + plugin without the pandas pin |
| `No module named 'pkg_resources'` when BRAKER4 schedules jobs (test 13) | `cbc` on PATH → ILP scheduler → `stopit` → `pkg_resources`, removed in setuptools 84 | `--scheduler greedy` |

### Lab SLURM profile

`$A/BRAKER4/profiles/weedlab_slurm/config.yaml`:

```yaml
executor: slurm
jobs: 20
cores: 80
max-threads: 16
use-singularity: true
singularity-prefix: /mnt/gs21/scratch/dasilvaf/IWGC_annotation/Amaranthus/singularity_images
singularity-args: '--no-mount resolv-conf -B /home -B /mnt/home -B /mnt/gs21 -B /mnt/ufs18 -B /mnt/research -B <A>/tmp --env "PREPEND_PATH=/opt/conda/bin"'
rerun-triggers: mtime
latency-wait: 120
default-resources:
  slurm_account: "general"
  slurm_partition: "general-long"
  tmpdir: "'<A>/tmp'"   # inner quotes needed: Snakemake evaluates resource strings as Python
```

- **Binds:** the default profile only binds `/home`. Without `/mnt/research` and `/mnt/gs21`, the containers cannot see the inputs.
- **Threads:** without `cores`/`max-threads`, the dry-run on the dev node capped every job at **5 threads** (the dev node's limit).
- **`/mnt/research` does not work inside containers.**
  - It is a symlink chain (`/mnt/research` → `/cvmfs/...` → `/gpfs/home/rs-028/...`) that does not exist in the container (`Error: could not open /mnt/research/...`).
  - Use the real path from `readlink -f`: `/mnt/ufs18/rs-028/Weed_lab/...`.
- **`tmpdir` in scratch** is needed because `samtools sort` and `merge_hints` write large temporary files.

### Protein evidence and BUSCO lineage

- **OrthoDB v12 Viridiplantae:**
  - command: `bash $A/BRAKER4/scripts/download_orthodb.sh Viridiplantae $A/proteins` (job `19709899`, 4 min 51 s);
  - output: `$A/proteins/Viridiplantae.fa`, 5.3 GB, **12,325,022 proteins**.
- **BUSCO lineage `embryophyta_odb12`:**
  - `eudicots_odb12` and `caryophyllales_odb12` do not exist;
  - `eudicots_odb10` is incompatible with BUSCO 6, which BRAKER4 uses;
  - the available odb12 plant sets are `embryophyta_odb12` and `viridiplantae_odb12`.

---

## 1. Evidence

### Test 1: Read QC and trimming

**Why.**
- We first aligned raw reads, which was a mistake.
- Reads from the sequencing facility usually still carry adapters, so they should go through **fastp**, with **FastQC + MultiQC** to check them.
- The raw-read jobs were cancelled before any alignment ran.

A check on the first 200,000 reads confirmed the adapter is **Nextera**, with no TruSeq:

| File | Nextera `CTGTCTCTTATACACATCT` | TruSeq `AGATCGGAAGAGC` | Mean length |
|---|---|---|---|
| AZ7650001-pairsR1 | 17.6 % | 0 | 96 |
| AZ7650001-pairsR2 | 18.4 % | 0 | 99 |
| AZ7650010-pairsR1 | **60.4 %** | 0 | 85 |
| AZ7650001-singles | 9.1 % | 0 | 81 |

Reads are already shorter than 100 bp, and pairs and singles are already split. So some processing was done before (probably quality trimming), but the adapters were not removed.

**How.** `$A/qc_trim/qc_trim_array.sb` (array 1–21, 5 at a time × 16 CPUs), per library:

```bash
NX=CTGTCTCTTATACACATCT
fastqc <LIB>-pairsR1/R2/singles                         # -> fastqc_raw/
fastp -w 16 -i <LIB>-pairsR1.fq.gz -I <LIB>-pairsR2.fq.gz \
  -o trimmed/<LIB>-trim_R1.fq.gz -O trimmed/<LIB>-trim_R2.fq.gz \
  --unpaired1 trimmed/<LIB>-unpaired1.fq.gz --unpaired2 trimmed/<LIB>-unpaired2.fq.gz \
  --adapter_sequence $NX --adapter_sequence_r2 $NX --trim_poly_g --length_required 36 \
  -j fastp/<LIB>.pairs.fastp.json -h fastp/<LIB>.pairs.fastp.html
fastp ... on <LIB>-singles.fq.gz -> trimmed/<LIB>-trim_singles.fq.gz
fastqc trimmed files                                    # -> fastqc_trimmed/
```

- The adapter is given explicitly because it is known.
- `--trim_poly_g` removes the poly-G tails from 2-color instruments (NovaSeq/NextSeq).
- `--length_required 36` drops very short reads.

`$A/qc_trim/multiqc.sb` writes `multiqc/raw/AmaPa_raw.html` and `multiqc/trimmed/AmaPa_trimmed.html`.

Containers:
- `quay.io/biocontainers/fastp:1.4.0--h43da1c4_0`;
- `fastqc:0.12.1--hdfd78af_0`;
- `multiqc:1.35--pyhdfd78af_2`.

**Result (2026-10-23).**
- Runtime: 21 tasks of 6–12 min each, ~55 min in total; MultiQC 4 min; trimmed reads 52 GB.
- **968.3 M read pairs in → 676.3 M pass (69.8 %).**
  - Almost all discarded reads are **adapter dimers** (pairs that are only adapter).
  - Low quality, N and too-short reads are each ≤ 1.2 %.

| Library | Pairs in (M) | Kept % | Reads with adapter % | Duplication % | Q30 after % |
|---|---|---|---|---|---|
| AZ7650001 | 27.2 | 87.8 | 28.1 | 21.1 | 98.4 |
| AZ7650002 | 34.7 | 89.3 | 31.5 | 18.4 | 98.4 |
| AZ7650003 | 53.6 | **57.3** | 57.4 | 49.4 | 98.4 |
| AZ7650004 | 38.8 | 73.2 | 42.5 | 31.2 | 98.3 |
| AZ7650005 | 45.1 | **57.1** | 57.2 | 49.4 | 98.4 |
| AZ7650006 | 41.9 | 76.2 | 40.8 | 33.3 | 98.4 |
| AZ7650007 | 48.3 | 69.8 | 47.7 | 43.5 | 98.4 |
| AZ7650008 | 45.8 | 66.4 | 49.8 | 45.6 | 98.4 |
| AZ7650009 | 35.8 | 83.4 | 33.1 | 31.2 | 98.5 |
| AZ7650010 | 52.8 | **41.4** | 70.1 | 61.2 | 98.4 |
| AZ7650011 | 53.4 | **51.4** | 60.3 | 53.2 | 98.4 |
| AZ7650012 | 39.9 | 70.6 | 46.1 | 36.6 | 98.4 |
| AZ7650013 | 33.4 | 96.5 | 20.4 | 11.7 | 98.4 |
| AZ7650014 | 41.4 | 93.6 | 26.3 | 20.5 | 98.4 |
| AZ7650015 | 43.0 | 92.3 | 26.9 | 16.6 | 98.4 |
| AZ7650016 | 49.2 | 95.0 | 20.1 | 14.1 | 98.4 |
| AZ7650017 | 96.7 | **43.5** | 70.3 | 65.8 | 98.4 |
| AZ7650018 | 32.7 | 95.3 | 23.8 | 13.3 | 98.4 |
| AZ7650019 | 35.5 | 83.8 | 42.3 | 25.7 | 98.4 |
| AZ7650020 | 84.4 | **47.3** | 64.3 | 66.4 | 98.4 |
| AZ7650021 | 34.5 | 95.4 | 22.9 | 17.7 | 98.4 |

- Real adapter content is **20–70 % of reads**, more than the quick 19-mer grep suggested (9–60 %).
- Six libraries (03, 05, 10, 11, 17, 20) have **many adapter dimers and high duplication (49–66 %)**, which points to low-input library prep.
  - They lose about half their reads but keep 21–40 M pairs each.
  - They also align worst (test 2).
- Base quality is fine everywhere (Q30 ≈ 98.4 % after trimming).

**Decision:** trim with fastp before any alignment. Now packaged as `pre_processing_IWGC.py trim` (test 8).

### Test 8: Pre-processing script

**Why.** Decision with the user: trimming is **not** part of the Snakefile. It is a separate script, [`preprocessing/pre_processing_IWGC.py trim`](Pre-processing), that runs FastQC → fastp → FastQC → MultiQC and writes `trimming_summary.tsv`.

**Test.** Library AZ7650001, 16 threads, inputs given through the symlinked `/mnt/research/...` path:
- job `20001961`: 5.5 min;
- final version, job `20003876`: 5.2 min.

**Result.** **Identical to test 1's manual trimming**:
- 27,237,546 → 23,901,918 pairs;
- the same base count, adapter-trimmed reads (15,332,626) and filter counts (6,074,836 adapter dimers, 591,648 too short, …).

The symlinked path works because the script binds real paths.

### Test 2: Alignment: BRAKER4 built-in vs manual HISAT2

**Why.** If our own BAMs were better, every later BRAKER4 run could reuse them through the `bam_files` column of `samples.csv`.

**What is compared.** Both tests use **HISAT2 from the same container** (`teambraker/braker3:v3.1.1`). So this is not HISAT2 vs another aligner: it is **BRAKER4's automatic alignment** vs **an alignment we control**.

| | **Test A: BRAKER4 aligns** | **Test B: we align** |
|---|---|---|
| Runs through | BRAKER4 rules `hisat2_index` + `hisat2_align`, only those targets requested | our own SLURM array (`build_index.sb`, `align_array.sb`) |
| Reads (fastp-trimmed) | pairs only (BRAKER4 has no input for singles) | pairs **+ singles + fastp unpaired reads** |
| HISAT2 options | default + `--dta` | `--dta --max-intronlen 50000` |
| CPUs | 5 jobs × 16 | array, 5 at a time × 16 |

- Both use the **unmasked** reference. HISAT2 ignores lowercase, so the BAMs stay valid for a soft-masked genome with the same sequence names.
- Test A sets `genome_masked` to the unmasked genome so BRAKER4 does not run RepeatMasker.
- BRAKER4 names each library after its R1 file without `_R1` (`AZ7650001-trim_R1.fq.gz` → `AZ7650001-trim.sorted.bam`).

Test B per library:

```bash
hisat2 -x index/genome -1 $T/$LIB-trim_R1.fq.gz -2 $T/$LIB-trim_R2.fq.gz \
  -U $T/$LIB-trim_singles.fq.gz,$T/$LIB-unpaired1.fq.gz,$T/$LIB-unpaired2.fq.gz \
  --dta --max-intronlen 50000 -p 12 --summary-file logs/$LIB.summary.txt \
  | samtools sort -@ 4 -m 2G -T $A/tmp/B_$LIB -o bam/$LIB.sorted.bam
samtools index -c bam/$LIB.sorted.bam
```

Jobs:
- QC/trimming `19711758`, MultiQC `19711759`;
- B index `19711762`, B align `19711763`;
- A `19722316` (the first A attempt, `19711764`, failed on the `tmpdir` quoting);
- report `19722317`.

`$A/reports/alignment_report.sh` builds `alignment_test_A_vs_B.md` (summary) and `.tsv` (per library). Timing for A comes from the Snakemake `benchmarks/`, for B from `sacct`.

**Result (2026-10-24).**

| | Test A (BRAKER4 built-in) | Test B (manual) |
|---|---|---|
| HISAT2 index | 2 min | 2 min |
| Wall time, 21 alignments (5 at a time) | 52 min (incl. Snakemake overhead) | 45 min |
| Sum of CPU time | **15.2 h** | **22.4 h** |
| Max RAM per job | 8.0 GB | 10.1 GB |
| Input reads | 676 M pairs | 676 M pairs + 39 M unpaired |
| Overall alignment rate (mean of 21) | 77.6 % | 77.2 % |
| Properly paired (per library) | 56–75 % | **same to 0.01 %** |
| BAM total | 45.3 GB | 46.2 GB |
| Libraries OK | 21/21 | 21/21 |

- Properly paired % is identical in every library. The extra single-end reads of B do not change the paired alignments. They align slightly worse, which pulls B's mean rate down.
- `--max-intronlen 50000` made no visible difference. B used ~50 % more CPU time, because it has more reads.
- The lowest libraries in both are AZ7650020 (61 %) and AZ7650017 (66–67 %): the ones with the most adapter dimers.
- The report's `mapped_reads` (`samtools flagstat` "mapped") counts alignment records, including both mates and secondary alignments, so it is larger than the read count. Compare `overall_align_rate` and `properly_paired_pct` instead.

**Decision:** use BRAKER4's built-in alignment on the trimmed reads. **Still to do:** test C with STAR (`--outSAMstrandField intronMotif`).

### Test 12: Iso-Seq: lima + isoseq refine

**What the raw file contains.** `isoseq_data/...ccs.bam` has **4,573,179 HiFi reads**:
- mean length ~1.6 kb (max 10.5 kb), read quality ~0.9997;
- the header shows that only `ccs` 6.3.0 (SMRT Link 11, Sequel II) was run: **no lima, no isoseq refine**.

Scan of the first 50,000 reads:

| Sequence | Found |
|---|---|
| NEB 5′ primer `GCAATGAAGTCGCAGGGTTGGG` | 86 % of reads (43 % each orientation) |
| Clontech 5′ primer | 0 % |
| 3′ primer `GTACTCTGCGTTGATACCACTGCTT` | 88 % |
| poly-A right before the 3′ primer | 94 % |
| primer in the middle of the read (concatemer) | 1.5 % |
| 16 bp before the 5′ primer | `TCACGTGCTCACTGTG` in almost every read; its reverse complement `CACAGTGAGCACGTGA` follows the 3′ primer |

- **Read structure:** `[TCACGTGCTCACTGTG][NEB 5′] cDNA [polyA][3′ primer][CACAGTGAGCACGTGA]`. That is, NEB kit primers plus one symmetric barcode.
- lima and refine are for Iso-Seq only. Illumina has no primers; its equivalent step (adapter trimming) was test 1.

**Why.**
- lima removes the primers and barcode and orients the reads.
- `isoseq refine` trims the poly-A and removes concatemers.
- The output is FLNC reads, the input for BRAKER4.
- lima needs the primer sequences as input; it does not discover them.

**Primer file.** First try: the PhaMi file `Phalaris_minor/inputs/Mplex_NEBNext_cDNA_primers_AO062_P1.fa`. It is the same NEB kit, but its 3′ entry is barcode bc1001 + the 3′ primer (`AO0620001_dT_bc1001_3p`). Counts in the first 50,000 AmaPa reads:

| Sequence | Reads (fwd + revcomp) |
|---|---|
| NEB 5′ primer `GCAATGAAGTCGCAGGGTTG` | 22,101 + 21,807 |
| 3′ primer `AAGCAGTGGTATCAACGCAGAGT` | 21,893 + 22,465 |
| PhaMi barcode bc1001 `CACATATCAGAGTGCG` | 0 + 0 |
| AmaPa barcode `TCACGTGCTCACTGTG` | 27,061 + 31,167 |

So `$A/isoseq/primers_AmaPa.fasta` uses the same layout with the AmaPa barcode:
```
>NEB_5p
GCAATGAAGTCGCAGGGTTG
>AmaPa_dT_bc_3p
TCACGTGCTCACTGTGAAGCAGTGGTATCAACGCAGAGT
```
The barcode was inferred from the reads. The official barcode sequences were requested from Corteva (2026-10-28).

**How.** `$A/isoseq/lima_refine.sb` (32 CPUs; lima 26.2.1 and isoseq 26.2.0 from biocontainers, `singularity_images/`):
```bash
lima --isoseq -j 32 ccs.bam primers_AmaPa.fasta AmaPa.fl.bam
isoseq refine -j 32 --require-polya AmaPa.fl.NEB_5p--AmaPa_dT_bc_3p.bam primers_AmaPa.fasta AmaPa.flnc.bam
```
Tested first on 100,000 reads (`test100k/`), then on the full BAM (`full/`, job `20053153`).

**Result.**

| | 100k test | Full BAM |
|---|---|---|
| CCS reads | 100,027 | 4,573,179 |
| Full-length (lima) | 89,792 (89.8 %) | 4,105,832 (89.8 %) |
| FLNC (no concatemer) | 89,139 | 4,070,016 (89.0 %) |
| **FLNC with poly-A** | 88,019 (88.0 %) | **4,021,352 (87.9 %)** |
| Time | 17 s | lima 3.6 min + refine 1 min |

- Control: lima with the PhaMi file on the same 100k reads keeps **1.72 %** (vs 89.8 %), so the barcode matters.
- The reads lost by lima are mostly 5′–5′ / 3′–3′ pairs and reads with a low end score, as expected.

**Output:** `$A/isoseq/full/AmaPa.flnc.bam` (4.3 GB), copied to `Weed_lab/Amaranthus/AmaPa_isoseq_flnc/`. It was used in Run 2 (test 13).

---

## 2. Repeat masking

### Test 3: Soft-masking with EDTA

**Why.** BRAKER needs a **soft-masked** genome: repeats in lowercase, with the sequence kept. EDTA outputs from the lab (2026-10-24, `EDTA_out/`):

| File | What it is |
|---|---|
| `...fasta.mod.EDTA.TEanno.gff3` | all annotated TEs (535,669 elements) |
| `...fasta.mod.EDTA.TEanno.sum` | summary: **48.4 % TE** (helitron 10.9 %, Copia 8.0 %, Mutator 6.1 %, Gypsy 5.7 %, …) |
| `...fasta.mod.EDTA.TElib.fa` | TE library (11 MB) |
| `...fasta.mod.MAKER.masked` | **hard-masked** genome for MAKER |

**`MAKER.masked` cannot be used for BRAKER.**
- It has 0 % lowercase and 18.9 % N, against 5.0 % N (gaps) in the original.
- So it is hard-masked, and only with a low threshold (mostly long TEs).

**How.** `bedtools maskfasta -soft` lowercases every interval of the GFF3 and leaves the rest unchanged.
- Job: `$A/genome/softmask_bedtools.sb` (SLURM `19808647`, 2 CPUs, 8 GB, **42 s**).
- Container: `quay.io/biocontainers/bedtools:2.31.1--h13024bc_3`.

```bash
bedtools maskfasta -soft -fi <genome.fasta> -bed <...EDTA.TEanno.gff3> -fo $A/genome/AmaPa.EDTA.softmasked.fa
```

**Result.** `$A/genome/AmaPa.EDTA.softmasked.fa` (md5 `2e64824710cfcd0f51c82c1883de669f`):
- 384,100,299 bp, 18 sequences;
- **46.63 % lowercase**, consistent with 48.4 % TE of the non-N length.

Checks:
- same 18 sequence names, in the same order as the original genome (EDTA's own files put `Chr00A` first);
- same sequence as the original, ignoring case;
- byte-identical to a first version made with a small Python script (`softmask_from_gff.py`).

**Decision:** bedtools soft-masking is the method. It is now the `softmask` rule of the Snakefile (test 7).

**New EDTA (2026-10-27).** EDTA was re-run with a new image and replaced `EDTA_out/`.
- The new `.sum` gives 47.43 % TE, against 48.4 % before.
- Soft-masked with bedtools: `$A/genome/AmaPa.EDTA_20261027.softmasked.fa`, 45.69 % of all bases, 48.09 % of non-N.
- **Run 1 used the first EDTA.** Run 2 ran EDTA itself (test 13).

### Test 7: EDTA rule of the Snakefile

**Why.** EDTA should replace RepeatModeler/RepeatMasker in the Snakefile, following the lab's commands in `Weed_lab/projects/Run_EDTA/02_scripts/run_cmd.sb`, but without hardcoded inputs.

**How.** Rule `edta`, with options from the config (`edta_species`, `edta_cds`, `edta_sensitive`, `edta_threads`):

```bash
EDTA.pl --genome inputs/<fasta_file> --species others --step all [--cds inputs/<edta_cds>] \
        --anno 1 --evaluate 0 --sensitive 0 --overwrite 1 --threads 8
```

The `softmask` rule then runs bedtools with `*.mod.EDTA.TEanno.gff3`. It first checks that every sequence in the GFF exists in the genome, because EDTA may shorten names longer than 15 characters.

**Image.** The lab's `Run_EDTA/images/EDTA_1.9.6.sif` is `quay.io/biocontainers/edta:1.9.6` + GNU grep/sed/gawk/findutils.
- The other image there, `EDTA_v1.9.6.sif`, has busybox `grep` and fails ("wrong built-in grep").
- In the pipeline it is `images/EDTA.sif`.

**Test.** `$A/edta_test/`, job `20002255`: Chr17A only (15.1 Mb), `--cds` = MAKER CDS of AmaPa, 8 threads.

| | |
|---|---|
| Runtime / peak RAM | **26 min / 1.2 GB** |
| TE (EDTA summary) | 21.99 % |
| Soft-masked by bedtools | 3,233,169 / 15,149,072 bp (21.3 %) |
| Outputs | `edta_outputs/Chr17A.fa.mod.EDTA.TEanno.gff3`, `.TElib.fa`, `.TEanno.sum`; `masking_outputs/Chr17A.fa.softmask.fasta` |

The TE % is lower than for the whole genome because the TE library was built from 15 Mb only. The test checks the rule, not the masking level.

Whole genome:
- lab run (`AmaPa_EDTA-19912043`): **15 h 54 min**, 8 CPUs, 21 GB RAM, 47.43 % TE;
- the Snakefile rule in Run 2: **14 h 44 min**, 47.51 % TE.

Both were one job for the whole genome (not one per chromosome). Chr17A alone was only the rule test above.

**Exact command of Run 2** (from the Snakemake log, `.snakemake/log/2026-10-28T132356.384355.snakemake.log`), run in `edta_outputs/` inside `images/EDTA.sif`:
```bash
EDTA.pl --genome $A/v3_structural_run2/inputs/Amaranthus_palmeri.reference.genome.fasta \
    --species others --step all \
    --cds $A/v3_structural_run2/inputs/Amaranthus_palmeri_reference.cds.fa \
    --anno 1 --evaluate 0 --sensitive 0 --overwrite 1 \
    --threads 8 > $A/v3_structural_run2/logs/edta.log 2>&1
```
- Same options as the lab script `Run_EDTA/02_scripts/run_cmd.sb`. Only the genome, the CDS and `--species` differ (the lab script is currently set to `Maize` for *Z. mays*).

**LTR module.** EDTA 1.9.6 `--step all` runs **LTRharvest** and **LTR_FINDER** by default and filters their candidates with LTR_retriever. No option is needed. Run 2 files in `edta_outputs/*.mod.EDTA.raw/LTR/`:

| Candidates | |
|---|---|
| LTRharvest (`*.harvest.combine.scn`) | 5,671 |
| LTR_FINDER (`*.finder.combine.scn`) | 2,720 |
| combined, input of LTR_retriever (`*.rawLTR.scn`) | 8,391 |

LTRharvest took about 4 min (13:29 → 13:33). The lab `EDTA_out/` keeps only the final files, but it is the same EDTA 1.9.6 with `--step all`.

### Test 11: Old vs new EDTA masking

**Why.** `EDTA_out/` was replaced with a re-run (same EDTA 1.9.6, new image, clean log). `AmaPa.v3` used the first run. Would re-annotating with the new one help?

**How.** Base-by-base comparison of the two bedtools soft-masked genomes (`genome/AmaPa.EDTA.softmasked.fa` vs `genome/AmaPa.EDTA_20261027.softmasked.fa`), over:
- the non-N bases;
- the `AmaPa.v3` CDS;
- the CDS of the 9 gap BUSCOs of test 10 (miniprot models from the genome BUSCO).

Scripts and output: `$A/edta_compare/` (`compare_mask.py`, `busco_loci_mask.py`).

**Result.**

| | Old EDTA | New EDTA |
|---|---|---|
| Soft-masked, % of non-N (365.0 Mb) | 49.08 % | 48.09 % |
| Masked in both | 47.65 % | |
| Masked only in this run | 1.43 % (5.2 Mb) | 0.44 % (1.6 Mb) |
| `AmaPa.v3` CDS bases masked (33.4 Mb) | 3.98 % | 3.07 % |
| Genes with ≥ 50 % of CDS masked | 716 | 627 (127 leave, 38 enter) |
| Genes with ≥ 80 % of CDS masked | 394 | 374 (49 leave, 29 enter) |

- The 9 gap BUSCOs have identical masking in both runs.
  - 7 are 0–19 % masked.
  - **2 are 100 % masked in both** (`201289at3193`, `1338165at3193`): EDTA calls real conserved genes TEs.

**Conclusion.**
- The two runs are almost the same. The new one masks slightly less, and less of the CDS.
- A re-run could change some of the ~165 genes whose masking changed, but BUSCO is not expected to move.
- Confirmed by Run 2 (test 13): BUSCO 98.7 % again.

---

## 3. Annotation runs

### Test 4: Run 1: BRAKER4, Illumina + proteins

**Why.** First full run (2026-10-26): EDTA outputs, Illumina data and built-in alignment. STAR and Iso-Seq come later.

| | |
|---|---|
| Directory | `$A/run1_illumina_builtin/` |
| Genome | `$A/genome/AmaPa.EDTA.softmasked.fa` (as `genome` and `genome_masked`, so BRAKER4 does not mask again) |
| RNA-seq | 21 trimmed pairs `$A/qc_trim/trimmed/<LIB>-trim_R1/R2.fq.gz` → BRAKER4 HISAT2 |
| Proteins | `$A/proteins/Viridiplantae.fa` (OrthoDB v12) |
| BUSCO | `embryophyta_odb12` |
| Mode | **ETP** (transcripts + proteins), genome pre-masked, 57 jobs |
| `config.ini` | example defaults, plus `cpus_per_task = 48`, `mem_of_node = 180000`, `max_runtime = 10080`, `braker3_image` = local `.sif` |
| Orchestrator | `run1.sb`, SLURM `19914622` |

The orchestrator command:

```bash
snakemake -s $A/BRAKER4/Snakefile --workflow-profile $A/BRAKER4/profiles/weedlab_slurm \
  --jobs 2 --max-threads 48 --set-resources hisat2_align:mem_mb=32000
```

- `--jobs 2 --max-threads 48` keeps it at ≤ 96 CPUs at a time.
- The profile's `max-threads: 16` (from test 2) would cap GeneMark/AUGUSTUS at 16 threads, hence `--max-threads 48`.

**Result (2026-10-26).** **11 h 40 min** (08:17 → 19:56), no errors, no reruns. Outputs in `$A/run1_illumina_builtin/output/AmaPa/results/`.

| Gene set | |
|---|---|
| Genes / transcripts | 24,442 / 29,665 (1.21 per gene) |
| Mean exons per transcript | 5.62 |
| Single-exon transcripts | 6,794 (22.9 %) |
| CDS length, mean / median | 1,340 / 1,101 bp |
| Sources in `braker.gtf` (genes) | AUGUSTUS 22,636, GeneMarkS-T 1,330, GeneMark.hmm3 476 |

| BUSCO `embryophyta_odb12` (n = 2026) | C | S | D | F | M |
|---|---|---|---|---|---|
| Genome (ceiling) | 98.8 % | 94.4 % | 4.4 % | 0.3 % | 0.9 % |
| **Predicted proteins** | **98.7 %** | 93.6 % | 5.0 % | 0.3 % | 1.0 % |

- The annotation recovers 1,999 of the 2,001 BUSCOs present in the genome.
- AUGUSTUS training: GeneMark-ETP 30,783 predictions → 19,103 ETP training genes → 5,004 training + 300 test genes.

| AUGUSTUS accuracy (300 test genes) | Nucleotide Sn / Sp | Exon Sn / Sp | Gene Sn / Sp |
|---|---|---|---|
| Before optimization | 96.7 / 85.2 % | 86.0 / 82.0 % | 39.3 / 33.7 % |
| After optimization | 96.7 / 85.5 % | 86.7 / 82.8 % | 40.0 / 34.4 % |

Versions: BRAKER4 0.5.0-beta, GeneMark-ETP 1.02, AUGUSTUS 3.5.0, HISAT2 2.2.1, StringTie 2.2.1, TSEBRA 23ef205, BUSCO 6.1.0, compleasm 0.2.8.

**About the BUSCO number.**
- BUSCO looks for 2,026 genes expected in single copy in all land plants, in the proteins it is given. It does not compare two annotations.
- The genome BUSCO searches the assembly directly and is the ceiling.
- BUSCO says nothing about false genes (TE ORFs, fragments) or the exact structure of the other ~22 k genes.
- The v1 MAKER annotation has **not** been BUSCO'd with the same lineage yet.

### Test 5: IWGC format of Run 1 and the phase bug

**Why.** Run 1 was run with BRAKER4 directly, not through the v3 Snakefile, so it only had BRAKER IDs (`g1.t1`). The IWGC deliverable is `<SP>.v3.gff3`.

**How.** The v3 Snakefile with `braker4_results` pointing to Run 1 (`$A/v3_structural/`; test 6). It runs:
- `finalize_gff3`: `braker.gtf` → GFF3 with IWGC IDs;
- `extract_sequences`: gffread proteins/CDS, longest isoform per gene;
- `busco`: BUSCO 6.1.0 on the longest isoforms.

Job `20000652`, 13 min.

**Result.**
- `AmaPa.v3.gff3`: 24,442 genes / 29,665 mRNAs, IDs `AmaPaChr01Ag000010`, `-mRNA-1`, `:1`, `:cds`.
- Features: 24,442 `gene`, 29,665 `mRNA`, 166,596 `exon`, 166,596 `CDS`. Exons = CDS (no UTRs, see test 9).
- BUSCO of the final proteins: C 98.7 % [S 93.6, D 5.0], F 0.3 %, M 1.0 %. That is the same as BRAKER4's own BUSCO, because the conversion removes no genes.

**Bug found in `finalize_gff3.py`.**
- The stats showed 11 CDS not ×3 and 5 proteins with internal stops, all from GeneMark.hmm3 models.
- 8 of those models start mid-codon (5′-partial: GTF frame 1 or 2 on the first CDS). The script always started the phase at 0, so they were translated in the wrong frame.
  - Example: `g14206.t1` has a first CDS with frame 1. The CDS became 358 nt (BRAKER: 357) and the protein got internal stops.
- **Fix:** the first phase now comes from the GTF frame of the 5′ CDS. For complete models nothing changes. Rerun: job `20001261`, 11 min.
- After the fix:
  - only the phase column of 8 mRNAs changed (26 CDS lines);
  - internal stops 5 → 0;
  - **every protein (29,665/29,665) matches BRAKER's `braker.aa`**.
- The 3 remaining "CDS not ×3" are 3′-partial models: no stop codon, and the CDS ends mid-codon. BRAKER writes an `X` for the incomplete last codon, gffread leaves it out. The rest of the protein is identical.
- *P. minor* `PhaMi.v3` has the same issue at small scale: 6 CDS not ×3 and 1 internal stop of 49,216. **Not regenerated yet.**

### Test 6: BRAKER4 inside the v3 Snakefile

**Why.** Run the whole annotation from the v3 pipeline instead of by hand.

**How.** New options in `structural/` (on `main` since `520a7ab`):
- `predictor: braker3 | braker4`;
- the `braker` rule (BRAKER4 mode):
  - writes BRAKER4's `samples.csv` and `config.ini` with `scripts/braker4_setup.py`;
  - runs BRAKER4's Snakemake on SLURM in `braker4_run/`, with BRAKER4's own environment and profile;
  - copies `braker.gtf`/`braker.aa` and the QC to `braker_outputs/`;
- `braker4_results`: reuse a finished BRAKER4 run (used for test 5);
- `run_structural_braker4.sb`: a 2-CPU orchestrator. Every other rule is its own SLURM job (`profiles/slurm/`).

Documentation: [Structural pipeline](Structural-Pipeline#braker4-predictor-braker4), [Configuration](Configuration).

**Checks.**
- For Run 1's inputs, `braker4_setup.py` writes a `samples.csv` **byte-identical** to the hand-made one, and a `config.ini` with the same keys and values. (A first version wrote `\r\n` line endings; fixed.)
- Dry-runs on `$A/v3_structural/`:
  - with the Run 1 inputs: "Nothing to be done";
  - full BRAKER4 run with EDTA: 9 jobs (`edta`, `softmask`, `faidx_masked`, `protein_db`, `braker`, `finalize_gff3`, `extract_sequences`, `busco`, `all`);
  - with the existing EDTA via `te_annotation_gff`: 8 jobs (no `edta`).
- A dry-run does not schedule jobs, so it missed the scheduler problem found in test 13.

### Test 13: Run 2: end-to-end Snakefile, EDTA + BRAKER4 dual

**Why.** Two open items in one run:
- the first **end-to-end** run of the v3 Snakefile (EDTA → soft-mask → BRAKER4 → GFF3 → BUSCO); Run 1 used BRAKER4 outside the Snakefile;
- **Iso-Seq**: BRAKER4 dual mode (Illumina + Iso-Seq + proteins), which should give better UTRs and maybe recover some gap BUSCOs (test 10).

**Pipeline change: Iso-Seq in `predictor: braker4`** (on `main` in `4c02be0`). BRAKER4 takes unaligned Iso-Seq reads in the `isoseq_fastq` column of `samples.csv` and aligns them itself with minimap2 (`splice:hq`).
- `isoseq_reads` (in `inputs/`) now also works with `braker4`. Rule `isoseq_fasta` converts the FLNC BAM to `braker_inputs/isoseq_reads.fa.gz`. The file is kept, not temporary, so BRAKER4 can resume.
- `braker4_setup.py --isoseq` fills `isoseq_fastq`. With RNA-seq this selects BRAKER4's **dual** mode.
- In this BRAKER4 version (`6a5ee16`), dual mode is **one** GeneMark-ETP run with both data types:
  - the 21 HISAT2 BAMs go in `rnaseq_sets`;
  - the minimap2 Iso-Seq BAM goes in `--long_bam`;
  - `gmetp.pl` then runs StringTie `--mix` (short + long reads) for each library.
  - The docstring of `merge_dual_etp.smk` ("run twice") is out of date: that rule is not run.
- Checked with a dry-run (10 jobs) and a `samples.csv` test.

**Set-up.** Workdir `$A/v3_structural_run2/` (Snakefile and scripts from the repo + the change above).

| Key | Value |
|---|---|
| `fasta_file` | `Amaranthus_palmeri.reference.genome.fasta` (unmasked; EDTA runs) |
| `te_annotation_gff`, `softmasked_genome` | empty: EDTA rule + bedtools |
| `edta_cds` | MAKER `Amaranthus_palmeri_reference.cds.fa` (same as `Run_EDTA`) |
| `isoseq_reads` | `AmaPa.flnc.bam` (test 12, 4.02 M FLNC) |
| `rnaseq_dir` | `$A/qc_trim/trimmed` (21 libraries, test 1) |
| `protein_files` | `Viridiplantae.fa` (OrthoDB v12) |
| BRAKER4 | 2 jobs × 48 CPUs, `mem_of_node` 180000 |

```bash
cd $A/v3_structural_run2 && sbatch run_structural_braker4.sb
```

**Attempt 1 (2026-10-28 13:23, orchestrator `20054326`).**
- `protein_db`, `isoseq_fasta` (4,021,352 reads), EDTA (13:29 → 04:13, **14 h 44 min**, 47.51 % TE) and the soft-mask all finished.
- The `braker` rule failed at once, before submitting any job. BRAKER4 reported `Mode: DUAL` with the right evidence, then stopped with `ModuleNotFoundError: No module named 'pkg_resources'`.
- Cause:
  - The v3 orchestrator runs in the `iwgc` env, which has the `cbc` solver on PATH. So BRAKER4's Snakemake (8.27.1, `envs/braker4`) picked the ILP job scheduler.
  - That scheduler imports `stopit`, which imports `pkg_resources`. `pkg_resources` no longer exists in setuptools 84.
  - Run 1 ran BRAKER4 outside the `iwgc` env: with no `cbc`, Snakemake fell back to the greedy scheduler (the harmless "PULP_CBC_CMD Not Available" message).
- **Fix:** the Snakefile now calls BRAKER4's Snakemake with `--scheduler greedy`. A dry-run confirmed that the resume starts at `braker`; EDTA is not rerun.

**Attempt 2 (2026-10-29, orchestrator `20099005`).** Finished on 2026-10-29 at 21:51, with no errors.

Durations:
- EDTA: 14 h 44 min;
- `braker` rule: 10:27 → 21:41, **11 h 14 min**, of which GeneMark-ETP took 5 h 05 min;
- finalize + BUSCO: 10 min.

Without the failed attempt, end-to-end time is about **26 h**.

**Result.** Run 2 = new EDTA mask + Iso-Seq. Run 1 = old EDTA mask, Illumina only.

| | Run 1 | Run 2 |
|---|---|---|
| Genes / mRNAs | 24,442 / 29,665 | **24,693 / 29,353** |
| Exons per mRNA | 5.62 | 5.52 |
| Single-exon mRNAs | 22.9 % | 22.9 % |
| Median protein length | 367 aa | 365 aa |
| Proteins not starting with M | 11 | 6 |
| AUGUSTUS accuracy (weighted) | 78.0 % | 78.3 % (nucleotide Sp 85.5 → 89.3 %) |
| Hints (after joining) | | 1,270,226 (809,691 intron) |
| **BUSCO C** | **98.7 %** (S 93.6, D 5.0, F 0.3, M 1.0) | **98.7 %** (S 93.5, D 5.1, F 0.3, M 1.0) |
| mRNAs with 5′ + 3′ UTR ([test 9](#test-9-utrs-from-braker4)) | 52.6 % | **63.7 %** |

- The gap BUSCOs are covered in [test 10](#test-10-busco-gap-how-far-is-99-): 2 were recovered and 2 others lost, so the net change is 0.

**Gene models, Run 1 vs Run 2.** `$A/run1_vs_run2/compare_models.py` compares the two GFF3 files by CDS: a transcript matches when its whole CDS chain is identical, and genes match when they overlap on the same strand.
```bash
python3 compare_models.py AmaPa_v3_braker4_out/annotation/AmaPa.v3.gff3 v3_structural_run2/final_outputs/AmaPa.v3.gff3
```

| | Genes |
|---|---|
| Run 1 genes with exactly the same CDS (all isoforms) in Run 2 | 19,995 (82 %) |
| Run 1 genes sharing ≥ 1 identical isoform | 22,507 (92 %) |
| Run 1 genes overlapping > 1 Run 2 gene (split) / Run 2 genes overlapping > 1 Run 1 gene (merged) | 522 / 505 |
| Run 1 only (no overlapping Run 2 gene) | 1,381: 69 % single-exon, median 181 aa, 26 % < 100 aa |
| Run 2 only | 1,579: 52 % single-exon, median 164 aa, 26 % < 100 aa |
| All genes, for comparison | Run 1: 25 % single-exon, median 356 aa, 6 % < 100 aa; Run 2: 25 %, 358 aa, 6 % |

The genes that differ are mostly small and single-exon, so the core gene set is stable. Iso-Seq mainly changes UTRs and isoforms.

In Run 2, minimap2 aligned the 4.02 M FLNC reads in 4 min (48 CPUs). The BAM is temporary in BRAKER4, so its mapping rate was not kept.

**Conclusions.**
1. The end-to-end v3 Snakefile works with EDTA + BRAKER4 dual mode, after the `--scheduler greedy` fix.
2. Iso-Seq does not change BUSCO or gene structure much. This is expected, because the gene set already matches the genome ceiling.
3. **Iso-Seq improves the UTRs**: +11 points of mRNAs with both UTRs, above v1 MAKER (test 9).

---

## 4. Quality of the annotation

### Test 10: BUSCO gap: how far is 99 %?

**Why.** The target is 99 % complete BUSCOs, possibly by adding Helixer models where BRAKER has no gene. Before running Helixer: which BUSCOs are missing from the annotation, and could Helixer fill them?

**How.**
- BUSCO 6.1.0 `-m genome` (miniprot) on the soft-masked genome, run again because BRAKER4 keeps only the summary (job `20009847`, 32 CPUs, 7 min).
- Each BUSCO compared between the genome and the `AmaPa.v3` proteins (`full_table.tsv`, duplicated counted as complete).
- Files: `$A/busco_gap/` (`cmp.tsv`, `loci.txt`).

**Result (Run 1).** 99.0 % = 2,006 of 2,026 (2,005 rounds to 99.0 %). The annotation has 1,999 (98.7 %), the genome 2,001 (98.8 %; compleasm 2,003).

| Genome → annotation | BUSCOs |
|---|---|
| complete → complete | 1,992 |
| complete → fragmented | 4 |
| complete → missing | 5 |
| fragmented/missing → complete | 7 |
| fragmented/missing in both | 18 (15 missing in both) |

- Upper bound if all 9 genome-complete BUSCOs were annotated: 2,008 (99.1 %).
- Where the 9 lie (genome BUSCO locus vs `AmaPa.v3` genes), and their status in Run 2:

| BUSCO | Locus | Run 1 | Overlapping Run 1 genes | Run 2 |
|---|---|---|---|---|
| 1280416at3193 | Chr14A:779,223-781,025 (−) | missing | none | missing |
| 1336069at3193 | Chr07A:2,471,597-2,482,745 (−) | missing | none | missing |
| 201289at3193 | Chr02A:19,862,446-19,873,546 (−) | missing | none | missing |
| 1345216at3193 | Chr03A:6,031,875-6,077,072 (−) | missing | `g047240` (1.1 kb inside the locus) | missing |
| 182010at3193 | Chr04A:24,521,341-24,522,526 (+) | missing | `g074300` (5.9 kb, spans the locus) | **complete** |
| 1285362at3193 | Chr06A:19,914,097-19,914,923 (−) | fragmented | `g102860` | fragmented |
| 1307661at3193 | Chr09A:4,071,989-4,092,036 (+) | fragmented | `g138670` + `g138680`: split gene | **complete** |
| 1338165at3193 | Chr07A:8,074,827-8,079,254 (−) | fragmented | `g113280` (truncated) | fragmented |
| 1339908at3193 | Chr13A:14,176,840-14,199,681 (+) | fragmented | `g191910`…`g191940`: split gene | fragmented |

**Run 2:**
- It recovers 2 of the 9, but loses 2 others that are complete in the genome and in Run 1. The net change is 0.
- The union of complete BUSCOs from Run 1 and Run 2 is 2,001 (98.8 %), the genome's own value.
- Comparison of the three full tables: `$A/v3_structural_run2/tmp/busco_cmp/`.

**Conclusion.**
- Adding only gene models that do not overlap a BRAKER gene (`agat_sp_complement_annotations.pl`) can recover **at most 3** → 2,002 = **98.8 %**.
- The other 6 need **replacing** wrong BRAKER models (split or truncated genes), not adding new ones.
- So 99 % is just above what the assembly supports (genome BUSCO 98.8 %).

**Helixer:** see [Figuring out: Helixer](Figuring-Out-Helixer#h3-integration-with-braker4-run-2). Adding the non-overlapping Helixer genes to Run 2 recovers 4 of the 9 (98.9 %), but adds 2,998 genes, mostly without evidence. TSEBRA-filtered additions recover 1–2.

**Note on `Run_Helixer/02_scripts/integrate_results.sb`.**
- `agat_sp_complement_annotations.pl` adds whole Helixer **genes** whose CDS do not overlap a reference CDS. It does not transfer UTRs to reference genes.
- In `LolRi_v01.0_final.gff3`: 48,588 `IWGC_v1` genes (with their own 12,786 5′ UTRs) + **43,377 `Helixer` genes**. All `Helixer` UTRs are on those added genes.

### Test 9: UTRs from BRAKER4

**Why.** `AmaPa.v3.gff3` has no UTRs (exons = CDS). Gene finders predict only the coding region.

**How BRAKER4 adds UTRs.** Rule `add_utr` → `stringtie2utr.py` (K. Hoff):
- it takes the StringTie assembly made inside GeneMark-ETP: Illumina only in Run 1, Illumina + Iso-Seq (`--mix`) in Run 2;
- for each BRAKER transcript, it looks for a StringTie transcript with the **same intron chain** (single-exon genes: overlap);
- it copies that transcript's ends as UTRs, capped at 5 kb.

The result is a separate file, `braker_utr.gtf`. `braker.gtf` stays CDS-only, because the ends of short-read assemblies are imprecise (coverage drops, read-through into neighbours).

**Artefacts in `braker_utr.gtf`.** They must be excluded from any count:
- "3′ UTR" features that are exactly the 3-bp stop codon, one on nearly every transcript (Run 1: 29,677);
- UTR segments overlapping the CDS or stop (Run 1: 324);
- `exon` lines not extended over the UTRs.

**Comparison with v1 (MAKER).** `$A/utr_compare/utr_stats.py` reads either a BRAKER `braker_utr.gtf(.gz)` or a GFF3 with `five_prime_UTR`/`three_prime_UTR` (v1), and drops the artefacts above:

```bash
cd $A/utr_compare
python3 utr_stats.py \
  v1_MAKER=/mnt/ufs18/rs-028/Weed_lab/Amaranthus/AmaPa_maker_out/AmaPa_v01.0.gff \
  Run1=/mnt/ufs18/rs-028/Weed_lab/Amaranthus/AmaPa_v3_braker4_out/braker4_raw/braker_utr.gtf.gz \
  Run2=$A/v3_structural_run2/braker4_run/output/AmaPa/results/braker_utr.gtf.gz > utr_stats.tsv
```

| | v1 (MAKER) | Run 1 (Illumina) | Run 2 (Illumina + Iso-Seq) |
|---|---|---|---|
| mRNAs | 24,873 | 29,665 | 29,353 |
| Artefacts dropped | 0 | 29,742 | 29,406 |
| mRNAs with any UTR | 15,196 (61.1 %) | 16,210 (54.6 %) | **19,143 (65.2 %)** |
| mRNAs with 5′ **and** 3′ UTR | 13,774 (55.4 %) | 15,599 (52.6 %) | **18,687 (63.7 %)** |
| mRNAs with 5′ UTR (median length) | 14,057 (56.5 %; 126 bp) | 15,838 (53.4 %; 166 bp) | 18,900 (64.4 %; 163 bp) |
| mRNAs with 3′ UTR (median length) | 14,913 (60.0 %; 315 bp) | 15,971 (53.8 %; 290 bp) | 18,930 (64.5 %; 325 bp) |
| **Genes** with a 5′ + 3′ UTR mRNA | 13,774 / 24,873 (55.4 %) | 14,195 / 24,442 (58.1 %) | **17,338 / 24,693 (70.2 %)** |

- v1 has one mRNA per gene; v3 has ~1.2. So the gene-level row is the fairer comparison.
- **Iso-Seq gives UTRs to ~3,100 more genes than Run 1:** 70.2 % vs 58.1 % of genes.
- **Run 1 is already at about the level of v1.** It is 58.1 % vs 55.4 % per gene, slightly lower per mRNA.
- UTR lengths are similar in all three (median 5′ 126–166 bp, 3′ 290–325 bp).
- The first Run 1 count (2026-10-27) gave 16,212 mRNAs with a UTR (15,842 5′, 15,975 3′) and median **segment** lengths of 131 / 266 bp. The table above sums segments per mRNA, hence the slightly different numbers.
- Correction: a first count of Run 1/Run 2 (2026-10-30) included the stop-codon artefacts. It gave 3′ UTRs on ~100 % of mRNAs and a wrong median of 70 → 230 bp.

**`add_utrs` option (2026-11-11).** Implemented as `scripts/add_utrs.py` after `finalize_gff3`, with Helixer UTRs as an optional second source: see [Figuring out: Helixer, H5](Figuring-Out-Helixer#h5-utrs-from-braker-and-helixer-labelled-by-source).
- It drops the artefacts above and clips the stop codon from 3′ UTRs (BRAKER's 3′ UTR starts on it).
- CDS, proteins and gene numbering are unchanged.
- AmaPa Run 2 BRAKER UTRs: 18,566 of 29,353 BRAKER mRNAs (63.3 %) with both UTRs.

---

## 5. Functional annotation

### Test 14: Functional annotation of AmaPa v3

**Why.** The final AmaPa v3 gene set (`AmaPa_v3_final/structural/AmaPa.v3.gff3`, BRAKER4 Run 2 + UTRs + Helixer genes) needs the functional annotation. The functional TSV is written as before, and also a functional GFF3 in the IWGC v1 release layout ([Functional GFF3](Functional-GFF3)).

**How.** The functional Snakefile (`functional/` of the repo) runs in its own folder, separate from the structural run:
```
/mnt/gs21/scratch/dasilvaf/IWGC_annotation/Amaranthus/functional_AmaPa_v3/
  Snakefile, config.yaml, run_functional.sb, scripts/   # git archive of functional/
  databases/   # hard links (cp -al) to IWGC_annotation/functional/databases (no extra files)
  images/      # symlinks to the .sif images
  inputs/AmaPa.v3.gff3                                  # from AmaPa_v3_final (md5 7f6f52ee…)
  inputs/Amaranthus_palmeri.reference.genome.fasta      # real copy (a symlink to Weed_lab is not visible in the containers)
  inputs/ncbi_protein2geneid.tsv                        # GeneID map, see below
```
`config.yaml`: `species_name: AmaPa`, `final_filtering_gff: AmaPa.v3.gff3`, `ncbi_geneid_map: inputs/ncbi_protein2geneid.tsv`. Run with `sbatch --job-name=AmaPa_functional run_functional.sb` (1 node).

**Jobs.**

| Job | What | Result |
|---|---|---|
| 22189897 | first run | failed: `$HOME` over quota (Snakemake source cache in `~/.cache`) → `XDG_CACHE_HOME=$WD/tmp/cache` in the run scripts (`898027a`); genome symlink to Weed_lab not visible → real copy |
| 22191711 | run, 15 h | failed at 00:25 on 2026-12-03: scratch reached its **1,000,000-file limit** (not shown by `quota`), mostly BRAKER4 GeneMark-ES of the blackgrass runs. Done: AGAT, gffread, MMseqs2 UniRef50 + herbicide resistance, HMMER, SignalP/TargetP, InterProScan chunks 1–10 of 13 |
| 22245763 | resumed, 8 h | InterProScan 11–13 and MultiLoc2 done. MMseqs2 NCBI refused the database: **its first header had no `>`** (see below) |
| 22256275 | resumed, 9 min | MMseqs2 NCBI (8 min, 20 threads), best hits, TSV, functional GFF3 |
| 22279052 | GeneID map + GFF3 again | 13,153 of the 19,225 NCBI best-hit accessions have a GeneID in the current `gene2refseq` |
| 22294487 | test: why v1 has more GeneIDs | see *GeneID* below |
| 22298653 | new `ncbi_geneid` rule + column 2 kept (`d5ccfdc`) | 24,018 genes with a GeneID; column 2 `BRAKER4` / `Helixer` |

**Database fix.** `databases/current/GenomesDatabase.v1.fixed.prot` had been made in October with an older repair script that fixed the glued headers but not the missing `>` of the first record (`NP_001030613.1`). The check in the `mmseqs2` rule stopped the search. The file was rewritten with the `>` (5,989,485 records, no glued headers) in `IWGC_annotation/functional/databases/current/` and linked into the AmaPa folder; the old `.index` (samtools faidx, now off by one byte, not used by the pipeline) was renamed `*.index.stale_20261203`. Earlier runs that used this file only lost the name of that one Arabidopsis record (first line read as sequence), so at most a gene whose best hit was that protein is affected.

**GeneID.** v1 had a GeneID for 99.8 % of its NCBI hits, the first v3 GFF3 only for 77 %. The v1 GFF3 writer was never published, but its GeneIDs must come from a protein → GeneID table made when the database was built. Since then RefSeq replaced many of the database proteins by a new version (`XP_002269785.3` → `.4`), and the current `gene2refseq` lists only the new one: of the hits shared with v1, only 10,588 of 15,220 accessions are still there with the same version, and 3,640 of the 4,573 accessions left without a GeneID had one in v1. Test (job 22294487): matching the accession without its version recovers 3,877 of the 5,560 genes, with the same GeneID as v1 in 2,679 of 2,687 cases (99.7 %); the v1 pairs add 1,215 more; 468 remain. Both are now the `ncbi_geneid` rule (automatic, `d5ccfdc`); for AmaPa `ncbi_geneid_previous_gffs` lists `AmaPa_v01.0.gff`. Result: 13,153 accessions exact, 4,093 other version, 1,287 from v1, 692 none → **24,018 genes with a GeneID**, 468 `NA`.

**Results.** 25,356 proteins (longest isoform per gene). 8 genes have no protein: their models are incomplete (no start or stop codon) and `gffread -J` drops them; they are `Note=Unknown Protein` in the GFF3.

| Proteins with | n | % |
|---|---|---|
| NCBI hit with a product name | 24,484 | 96.6 |
| UniRef50 hit | 24,587 | 97.0 |
| InterProScan domain (IPR) | 22,200 | 87.6 |
| Pfam domain (HMMER) | 23,598 | 93.1 |
| GO terms | 17,518 | 69.1 |
| herbicide-resistance hit | 200 | 0.8 |

Functional GFF3 compared with the v1 release `AmaPa_v01.0.gff` (MAKER; its 26,353 genes include 1,480 tRNA genes):

| Genes | v1 | v3 |
|---|---|---|
| in the GFF3 | 26,353 | 25,364 |
| with `Dbxref` (NCBI hit) | 20,996 | 24,486 |
| … with a GeneID | 20,960 | 24,018 |
| with `Ontology_term` | 13,476 | 17,518 |
| `Note` with an InterProScan match | 18,565 | 22,137 |
| `Note=Unknown Protein` | 5,357 | 880 |

- Layout identical to v1: `Dbxref`, `Ontology_term`, `Note` on the gene line; mRNA/exon/CDS/UTR IDs as in v1. Coordinates and features identical to `AmaPa.v3.gff3` (`cut -f1,3-8` diff empty). Column 2 as in the structural GFF3: `Helixer` for Helixer genes and Helixer UTRs (16,155 lines), `BRAKER4` otherwise (`IWGC_v3` in the first version).
- Best-hit species: *Beta vulgaris* 9,168, *Chenopodium quinoa* 7,439, *Spinacia oleracea* 4,902. No subject dominates (most frequent: 246 genes).
- **CYP (P450) names:** same naming as v1, because both come from the NCBI product names of the same database. 158 v3 genes vs 116 v1 genes have a `cytochrome P450` NCBI name; 61 of the 70 v1 names (e.g. `cytochrome P450 76AD1-like`) occur again.

**Files.** `functional_AmaPa_v3/functional_outputs/`: `functional_annotation.tsv` (assembly order), `functional_annotation.alphabetical.tsv`, `AmaPa.functional.gff3`, `AmaPa_outputs_list`.

---

## Open items and next steps

| Item | Status |
|---|---|
| ~~Decide which run is the AmaPa v3 deliverable~~ | done: Run 2 + UTRs + Helixer, `AmaPa_v3_final/` (2026-11-23) |
| ~~`add_utrs` option (test 9), then the UTRs of Run 2 in `AmaPa.v3.gff3`~~ | done: `AmaPa_v3_final/` |
| Test C: STAR alignment vs BRAKER4's HISAT2 | planned |
| Helixer: integration and optional Snakefile branch, see [Figuring out: Helixer](Figuring-Out-Helixer) | in progress |
| BUSCO of the v1 MAKER annotation `AmaPa_v01.0` with `embryophyta_odb12` / BUSCO 6.1.0 | proposed |
| ~~Functional annotation of `AmaPa.v3`; keep the old CYP (P450) family names~~ | done (test 14); same NCBI naming as v1. Delivered in `AmaPa_v3_final/functional/` (2026-12-04) |
| Regenerate `PhaMi.v3.gff3` with the phase fix | to decide |
| Confirm the Iso-Seq barcode with Corteva | requested (2026-10-28) |
| Write up BRAKER4 vs BRAKER3 | pending |
| ~~Iso-Seq: lima → refine → FLNC~~ | done (test 12) |
| ~~BRAKER4 Illumina + Iso-Seq run; first end-to-end Snakefile run~~ | done (test 13) |

---

## Log

**2026-10-23**
- Inputs reorganized in `Weed_lab/Amaranthus/`.
- Installed BRAKER4 (Snakemake 8.18.2 + SLURM plugin 2.6.0). Fixed the pip keyring hang, the NVIDIA index, the `~/.local` packages and the pandas pin. Created the `weedlab_slurm` profile.
- OrthoDB v12 Viridiplantae downloaded (job `19709899`). BUSCO lineage `embryophyta_odb12`.
- Alignment tests first submitted on **raw** reads; the index failed on the `/mnt/research` symlink path. Decision: trim first. Raw-read jobs cancelled.
- Test 1 (QC/trimming, ~55 min) done. Test B done. Test A failed on the profile `tmpdir` quoting; fixed and resubmitted.

**2026-10-24**
- Test A done (52 min). Test 2 conclusion: the alignments are practically identical; use BRAKER4's built-in alignment.
- EDTA outputs added. Test 3: soft-masked genome with bedtools (42 s).

**2026-10-26**
- Iso-Seq CCS BAM inspected: raw; NEB primers + one symmetric barcode inferred from the reads.
- Plan: run BRAKER4 with EDTA + Illumina (built-in alignment). Run 1 submitted (`19914622`) and done in 11 h 40 min.

**2026-10-27**
- Test 4 results: 24,442 genes, BUSCO 98.7 % (genome 98.8 %).
- `EDTA_out/` replaced with a re-run (new image, 47.43 % TE).
- v3 Snakefile adapted to BRAKER4 (test 6). `AmaPa.v3.gff3` generated from Run 1 (test 5). Phase bug found and fixed.
- Trimming moved to `pre_processing_IWGC.py` (test 8). EDTA replaces RepeatModeler/RepeatMasker in the Snakefile (test 7).
- UTRs in `braker_utr.gtf` analysed (test 9).
- Pipeline merged into `main` (`520a7ab`). Deliverable copied to `Weed_lab/Amaranthus/AmaPa_v3_braker4_out/`.
- Test 10: genome BUSCO rerun (`20009847`, 7 min); 9-BUSCO gap analysed, only 3 outside BRAKER genes.
- Test 11: old vs new EDTA soft-masking compared; nearly identical, gap BUSCOs unaffected.

**2026-10-28**
- AmaPa Iso-Seq BAM confirmed in `isoseq_data/`. The PhaMi primer file has the wrong barcode for AmaPa, so an AmaPa primer file was built.
- Test 12: lima + refine → 4.02 M FLNC reads (87.9 %) in ~5 min. Barcodes requested from Corteva.
- Iso-Seq wired into the `braker4` mode of the Snakefile. Test 13 (Run 2: end-to-end, EDTA + BRAKER4 dual) submitted (`20054326`).
- Weed_lab organized:
  - `AmaPa_isoseq_flnc/` (FLNC BAM, lima/refine reports, primers);
  - `AmaPa_v3_braker4_out/analyses/` (tests 10, 11);
  - READMEs and md5sums updated.

**2026-10-29**
- Run 2: EDTA finished (14 h 44 min). The BRAKER4 step failed on the ILP scheduler / `pkg_resources`. Fixed with `--scheduler greedy`; resumed (`20099005`).
- BRAKER4 dual mode checked in the code: one combined GeneMark-ETP run, not two runs merged.

**2026-10-30**
- Run 2 done (finished 2026-10-29 21:51): 24,693 genes, BUSCO 98.7 %. 2 gap BUSCOs recovered, 2 others lost.
- Iso-Seq changes committed to `main` (`4c02be0`).
- UTRs compared with v1 MAKER (`utr_stats.py`, artefacts excluded). Genes with a 5′ + 3′ UTR: v1 55.4 %, Run 1 58.1 %, Run 2 70.2 %. An earlier count that included the stop-codon artefacts was corrected.
- Page reorganized by stage: evidence, masking, runs, quality.

**2026-11-03**
- Run 2 copied to `Weed_lab/Amaranthus/AmaPa_v3_braker4_isoseq_out/` (407 MB, md5sums OK).
- Run 1 vs Run 2 gene models compared: 82 % of Run 1 genes identical; the ~1,400–1,600 genes unique to each run are mostly small single-exon models.

**2026-11-05 – 06**
- Helixer tests moved to their own page: [Figuring out: Helixer](Figuring-Out-Helixer).
- Test 7: exact EDTA command of Run 2 and the LTR module (LTRharvest + LTR_FINDER → LTR_retriever) documented.

**2026-11-23**
- Run 2 files in Weed_lab had kept group `psm` (`cp -p`), so lab members could not open them; set to `Weed_lab` with setgid on every folder.
- The delivered Run 2 GFF3 had no UTRs: BRAKER4 writes them to `braker_utr.gtf`, which the GFF3 step did not read before `add_utrs`.
- **Final AmaPa v3** copied to `Weed_lab/Amaranthus/AmaPa_v3_final/`: Run 2 + UTRs + 671 Helixer genes, 25,364 genes, 22,152 mRNAs (73.8 %) with both UTRs, BUSCO 98.8 %; README + md5sums. Run 2 README points to it.

**2026-12-02 – 04**
- Test 14: functional annotation of AmaPa v3 in its own folder (`functional_AmaPa_v3/`). Two failures from the cluster (home quota, scratch file limit), one from the NCBI database (first header without `>`), all fixed and resumed.
- Done: 25,356 proteins, 96.6 % with an NCBI product name, 87.6 % with an InterPro domain; functional GFF3 in the v1 layout, 18,926 genes with a GeneID.
- Functional outputs copied to `Weed_lab/Amaranthus/AmaPa_v3_final/functional/` (GFF3, TSVs, raw tool outputs, run config; README + md5sums; group `Weed_lab`).
- GeneIDs: v1 had more because its protein → GeneID table is older than RefSeq's version updates; the new automatic `ncbi_geneid` rule (other version of the accession, then the v1 GFF3) gives 24,018 genes with a GeneID. Functional GFF3 column 2 now keeps `BRAKER4` / `Helixer`. Fresh GitHub clone: both Snakefiles pass a dry run.
- IWGC functional databases (repaired NCBI set, herbicide-resistance set) copied to `Weed_lab/software/IWGC_functional_databases/` (README + md5sums); setup page points there and lists the download commands of the public ones.

**2026-12-08**
- `AmaPa_v3_final/annotation/` renamed to `structural/`, next to `functional/` (READMEs and md5sums updated).

**2026-12-20**
- Weed_lab folder standardized (same layout for every species): `AmaPa_v3_final/` → `AmaPa_v3/`, `AmaPa_maker_out/` → `AmaPa_v1/`, Run 1/Run 2 → `intermediate/`, genome → `genome/`, reads and FLNC → `evidence/`. Old names are links; `EDTA_out/` stays (not group-writable) and is linked from `genome/`. READMEs and md5sums updated; no file lost (checked by size + name).
