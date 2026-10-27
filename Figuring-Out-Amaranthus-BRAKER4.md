# Figuring out: *Amaranthus palmeri* with BRAKER4

[← Figuring out](Figuring-Out)

**Status (2026-10-27):** Run 1 (BRAKER4, Illumina + proteins) finished: 24,442 genes, BUSCO 98.7 % on the proteins. Earlier status (2026-10-24): BRAKER4 is installed in scratch. Reads are QC'd and adapter-trimmed. **Alignment tests A and B are done: the results are practically identical.** The EDTA softmasked genome has been built. Next: the Iso-Seq primers, then the first BRAKER4 runs.

---

## Contents
- [Goal](#goal)
- [Where everything is](#where-everything-is)
- [Input data](#input-data)
- [Environment setup](#environment-setup)
- [Read QC and trimming](#read-qc-and-trimming)
- [Alignment tests A and B](#alignment-tests-a-and-b)
- [Report](#report)
- [Softmasked genome (EDTA)](#softmasked-genome-edta)
- [Notes and things we noticed](#notes-and-things-we-noticed)
- [Waiting on](#waiting-on)
- [Next steps](#next-steps)
- [Log](#log)

---

## Goal

Re-annotate *Amaranthus palmeri* (species code **AmaPa**) with **BRAKER4**, using Illumina RNA-seq and PacBio Iso-Seq as evidence. The questions from John:

1. How is BRAKER4 different from BRAKER3?
2. Illumina reads: does the alignment built into BRAKER4 work as well as one we run ourselves?
3. How do we integrate the Iso-Seq reads?
5. Compare BUSCO between the runs.

We start with **question 2**, because it does not need the softmasked genome or the Iso-Seq primers.

---

## Where everything is

All work is in **scratch**. The `Weed_lab` research space is only **read** (inputs). Nothing is written there.

| What | Path |
|---|---|
| Inputs (read-only) | `/mnt/research/Weed_lab/Amaranthus/` = real path **`/mnt/ufs18/rs-028/Weed_lab/Amaranthus/`** (use this one inside containers, see below) |
| Work directory (`$A`) | `/mnt/gs21/scratch/dasilvaf/IWGC_annotation/Amaranthus/` |
| BRAKER4 clone | `$A/BRAKER4` (commit `6a5ee16`) |
| Python environment | `$A/envs/braker4` |
| Environment variables | `$A/braker4_env.sh` (load it with `source`) |
| Lab SLURM profile | `$A/BRAKER4/profiles/weedlab_slurm/config.yaml` |
| Container images | `$A/singularity_images/` (cache in `$A/singularity_cache`) |
| OrthoDB proteins | `$A/proteins/Viridiplantae.fa` |
| QC and trimmed reads | `$A/qc_trim/` |
| Test A | `$A/test_A_builtin_hisat2/` |
| Test B | `$A/test_B_manual_hisat2/` |
| Softmasked genome | `$A/genome/AmaPa.EDTA.softmasked.fa` |
| Reports | `$A/reports/` |
| Download logs | `$A/logs/` |

---

## Input data

Reorganized by John in `/mnt/research/Weed_lab/Amaranthus/`:

| File / folder | Content |
|---|---|
| `Amaranthus_palmeri.reference.genome.fasta` | 373 MB, 18 sequences (`Chr01A`, …). **Not masked.** |
| `illumina_data/` | 72 GB. 21 libraries `AZ7650001`–`AZ7650021`, each with `-pairsR1.fq.gz`, `-pairsR2.fq.gz` and `-singles.fq.gz` |
| `isoseq_data/` | 4.6 GB. `Amaranthus_palmeri_AP351_IsoSeq_m64371e_230311_195251.ccs.bam` + `.pbi` (raw CCS, primers **not** removed yet) |
| `AmaPa_maker_out/` | 81 MB. Output of the earlier MAKER annotation |

---

## Environment setup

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

BRAKER4 is a **Snakemake workflow**. Every bioinformatics tool runs inside its own container (`teambraker/braker3:v3.1.1`, `teambraker/braker3:isoseq`, BUSCO, AGAT, …), and Singularity pulls them on the first run. **There is no single all-in-one BRAKER4 image.** Only Snakemake and its SLURM plugin are installed on the host.

```bash
git clone https://github.com/Gaius-Augustus/BRAKER4.git $A/BRAKER4
conda create -p $A/envs/braker4 python=3.11 pip -y
source $A/braker4_env.sh
pip install snakemake==8.18.2 snakemake-executor-plugin-slurm==2.6.0
```

Result: snakemake 8.18.2, slurm plugin 2.6.0, pandas 2.3.3. `pip check` reports no broken requirements.

**Problems we hit:**

| Problem | Cause | Fix |
|---|---|---|
| `pip install` hangs for 30+ min with no output | pip waits on the system **keyring** | `PIP_KEYRING_PROVIDER=disabled` |
| pip tries `pypi.ngc.nvidia.com` | user pip config has an NVIDIA `extra-index-url` | `PIP_CONFIG_FILE=/dev/null` |
| `import pandas` fails (missing `pytz`/`dateutil`) | python picks up an old pandas from `~/.local` | `PYTHONNOUSERSITE=1` |
| `ResolutionImpossible` on `pip install -r requirements.txt` | BRAKER4's `requirements.txt` pins `pandas==2.0.2`, but `snakemake-executor-plugin-slurm==2.6.0` (same file) does not accept it | Install snakemake + plugin without the pandas pin |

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
  tmpdir: "'<A>/tmp'"   # inner quotes needed, see Log
```

- The default profile only binds `/home`. Without `/mnt/research` and `/mnt/gs21`, the containers cannot see the inputs.
- Without `cores`/`max-threads`, the dry-run on the dev node capped every job at **5 threads** (the dev node's limit). With them, the jobs get 16.
- **`/mnt/research` does not work inside containers.** It is a symlink chain (`/mnt/research` → `/cvmfs/...` → `/gpfs/home/rs-028/...`) that does not exist in the container. The first index job failed with `Error: could not open /mnt/research/.../Amaranthus_palmeri.reference.genome.fasta`. Use the real path from `readlink -f`: `/mnt/ufs18/rs-028/Weed_lab/...`.
- `tmpdir` in scratch is needed because `samtools sort` and `merge_hints` write large temporary files.

### Protein evidence: OrthoDB v12 Viridiplantae

```bash
cd $A/BRAKER4 && bash scripts/download_orthodb.sh Viridiplantae $A/proteins
```

Submitted as SLURM job `19709899` (4 min 51 s). Result: `$A/proteins/Viridiplantae.fa`, 5.3 GB, **12,325,022 proteins**.

### BUSCO lineage

**`embryophyta_odb12`.** We checked the BUSCO data server: `eudicots_odb12` and `caryophyllales_odb12` **do not exist** (only `eudicots_odb10`, which is incompatible with BUSCO v6 used by BRAKER4). Available odb12 plant sets: `embryophyta_odb12`, `viridiplantae_odb12`.

---

## Read QC and trimming

**We first aligned raw reads. That was a mistake.** John: reads from the sequencing facility usually still carry adapters, so run them through **fastp** before alignment, and use **FastQC + MultiQC** to check depth and quality. The first A/B jobs were cancelled before any alignment ran.

A check on the first 200,000 reads confirms it. The adapter is **Nextera**, and there is no TruSeq:

| File | Reads with Nextera `CTGTCTCTTATACACATCT` | TruSeq `AGATCGGAAGAGC` | Mean length |
|---|---|---|---|
| AZ7650001-pairsR1 | 17.6 % | 0 | 96 |
| AZ7650001-pairsR2 | 18.4 % | 0 | 99 |
| AZ7650010-pairsR1 | **60.4 %** | 0 | 85 |
| AZ7650001-singles | 9.1 % | 0 | 81 |

Reads are already shorter than 100 bp, and pairs and singles are already split. So **some** processing was done before (probably quality trimming), but the adapters were not removed.

### What runs

`$A/qc_trim/qc_trim_array.sb`: array 1–21, 5 at a time × 16 CPUs. For each library:

1. FastQC on the raw `pairsR1`, `pairsR2`, `singles` → `fastqc_raw/`
2. fastp on the pairs → `trimmed/<LIB>-trim_R1.fq.gz`, `-trim_R2.fq.gz`, plus `-unpaired1/2.fq.gz` (reads whose mate was dropped)
3. fastp on the singles → `trimmed/<LIB>-trim_singles.fq.gz`
4. FastQC on the trimmed files → `fastqc_trimmed/`

```bash
NX=CTGTCTCTTATACACATCT
fastp -w 16 -i <LIB>-pairsR1.fq.gz -I <LIB>-pairsR2.fq.gz \
  -o trimmed/<LIB>-trim_R1.fq.gz -O trimmed/<LIB>-trim_R2.fq.gz \
  --unpaired1 trimmed/<LIB>-unpaired1.fq.gz --unpaired2 trimmed/<LIB>-unpaired2.fq.gz \
  --adapter_sequence $NX --adapter_sequence_r2 $NX --trim_poly_g --length_required 36 \
  -j fastp/<LIB>.pairs.fastp.json -h fastp/<LIB>.pairs.fastp.html
fastp -w 16 -i <LIB>-singles.fq.gz -o trimmed/<LIB>-trim_singles.fq.gz \
  --adapter_sequence $NX --trim_poly_g --length_required 36 -j ... -h ...
```

- The adapter is given explicitly because we know it is Nextera.
- `--trim_poly_g` removes the poly-G tails from 2-color instruments (NovaSeq/NextSeq).
- `--length_required 36` drops very short reads.

`$A/qc_trim/multiqc.sb` writes two reports: `multiqc/raw/AmaPa_raw.html` and `multiqc/trimmed/AmaPa_trimmed.html` (FastQC + fastp).

Containers: `quay.io/biocontainers/fastp:1.4.0--h43da1c4_0`, `fastqc:0.12.1--hdfd78af_0`, `multiqc:1.35--pyhdfd78af_2` (saved as `.sif` in `$A/singularity_images/`).

### Results (2026-10-23)

Runtime: 21 tasks, 6–12 min each (5 at a time). Everything was done in ~55 min (15:43 → 16:39). MultiQC took 4 min. Trimmed reads: 52 GB.

**Total: 968.3 M read pairs in → 676.3 M pass (69.8 %).** Almost all the discarded reads are **adapter dimers**: pairs that are only adapter, with no plant sequence. Low quality, N and too-short reads are each ≤ 1.2 %.

| Library | Pairs in (M) | Reads kept % | Adapter dimers % | Reads with adapter trimmed % | Duplication % | Q30 after % |
|---|---|---|---|---|---|---|
| AZ7650001 | 27.2 | 87.8 | 11.2 | 28.1 | 21.1 | 98.4 |
| AZ7650002 | 34.7 | 89.3 | | 31.5 | 18.4 | 98.4 |
| AZ7650003 | 53.6 | **57.3** | | 57.4 | 49.4 | 98.4 |
| AZ7650004 | 38.8 | 73.2 | | 42.5 | 31.2 | 98.3 |
| AZ7650005 | 45.1 | **57.1** | | 57.2 | 49.4 | 98.4 |
| AZ7650006 | 41.9 | 76.2 | | 40.8 | 33.3 | 98.4 |
| AZ7650007 | 48.3 | 69.8 | | 47.7 | 43.5 | 98.4 |
| AZ7650008 | 45.8 | 66.4 | | 49.8 | 45.6 | 98.4 |
| AZ7650009 | 35.8 | 83.4 | | 33.1 | 31.2 | 98.5 |
| AZ7650010 | 52.8 | **41.4** | 57.6 | 70.1 | 61.2 | 98.4 |
| AZ7650011 | 53.4 | **51.4** | | 60.3 | 53.2 | 98.4 |
| AZ7650012 | 39.9 | 70.6 | | 46.1 | 36.6 | 98.4 |
| AZ7650013 | 33.4 | 96.5 | | 20.4 | 11.7 | 98.4 |
| AZ7650014 | 41.4 | 93.6 | | 26.3 | 20.5 | 98.4 |
| AZ7650015 | 43.0 | 92.3 | | 26.9 | 16.6 | 98.4 |
| AZ7650016 | 49.2 | 95.0 | | 20.1 | 14.1 | 98.4 |
| AZ7650017 | 96.7 | **43.5** | 55.5 | 70.3 | 65.8 | 98.4 |
| AZ7650018 | 32.7 | 95.3 | | 23.8 | 13.3 | 98.4 |
| AZ7650019 | 35.5 | 83.8 | | 42.3 | 25.7 | 98.4 |
| AZ7650020 | 84.4 | **47.3** | 51.5 | 64.3 | 66.4 | 98.4 |
| AZ7650021 | 34.5 | 95.4 | | 22.9 | 17.7 | 98.4 |

(Adapter dimer % was only extracted for 4 libraries so far. For the others it is ≈ 100 − kept %.)

**What it means:**
- Real adapter content is **20–70 % of reads**, much more than the quick 19-mer grep suggested (9–60 %).
- Six libraries (03, 05, 10, 11, 17, 20) have **lots of adapter dimers and high duplication (49–66 %)**. That points to library prep with little input material. They lose about half their reads, but still keep 21–40 M pairs each.
- Base quality is fine everywhere (Q30 ≈ 98.4 % after trimming).
- Reports: `$A/qc_trim/multiqc/raw/AmaPa_raw.html`, `$A/qc_trim/multiqc/trimmed/AmaPa_trimmed.html`.

---

## Alignment tests A and B

### What is being compared

Both tests use **HISAT2 from the same container** (`teambraker/braker3:v3.1.1`, saved as `$A/singularity_images/braker3_v3.1.1.sif`). So this is **not** HISAT2 vs another aligner. It compares **BRAKER4's automatic alignment** with **an alignment we control**.

| | **Test A: BRAKER4 aligns** | **Test B: we align** |
|---|---|---|
| Runs through | BRAKER4 rules `hisat2_index` + `hisat2_align` (Snakemake) | our own SLURM scripts |
| Reads (all trimmed by fastp) | trimmed pairs R1/R2 only (BRAKER4 has no input for singles) | trimmed pairs **+ singles + fastp unpaired reads** |
| HISAT2 options | default + `--dta` | `--dta --max-intronlen 50000` |
| Output | one sorted BAM + `.csi` per library | one sorted BAM + `.csi` per library |
| Used in BRAKER by | automatic | the `bam_files` column of `samples.csv` (BRAKER4 then skips its own alignment) |
| CPUs | 5 jobs × 16 CPUs = 80 | array, 5 at a time × 16 CPUs = 80 |

**Why test B matters:** if its BAMs are good, every later BRAKER test (Illumina only, Illumina + Iso-Seq, …) can reuse them, instead of realigning 21 libraries each time.

**Genome:** both tests use the **unmasked** reference. HISAT2 ignores softmasking (lowercase), and the EDTA-masked genome should have the same sequence names, so the BAMs remain valid for BRAKER.

### SLURM jobs

Current submission (the first one, `19710232`–`19710457`, was cancelled. It used raw reads, and its index failed on the `/mnt/research` path):

| Job ID | Name | What it does | Depends on |
|---|---|---|---|
| `19711758` (array 1–21, `%5`) | `AmaPa_qc_trim` | FastQC + fastp per library | – |
| `19711759` | `AmaPa_multiqc` | MultiQC raw vs trimmed | `19711758` OK |
| `19711762` | `AmaPa_B_index` | test B HISAT2 index | – |
| `19711763` (array 1–21, `%5`) | `AmaPa_B_align` | test B alignments | `19711758` + `19711762` OK |
| `19711764` | `AmaPa_testA` | test A Snakemake orchestrator | `19711758` OK |
| `19711765` | `AmaPa_report` | builds the A vs B report | end of `19711763` and `19711764` |

A and B run **at the same time**, each limited to 80 CPUs.

### Test A: files and commands

`$A/test_A_builtin_hisat2/samples.csv` (fastq paths shortened here):

```
sample_name,genome,genome_masked,protein_fasta,bam_files,fastq_r1,fastq_r2,sra_ids,varus_genus,varus_species,isoseq_bam,isoseq_fastq,busco_lineage,reference_gtf
AmaPa,<genome.fasta>,<genome.fasta>,,,<21 x $A/qc_trim/trimmed/<LIB>-trim_R1.fq.gz, ':'-separated>,<21 x ...-trim_R2.fq.gz>,,,,,,embryophyta_odb12,
```

- `genome_masked` is set to the unmasked genome **on purpose**. Otherwise BRAKER4 would first run RepeatMasker, which we do not want for an alignment-only test.
- `config.ini` is a copy of `config.ini.example`, with `cpus_per_task = 16`, `mem_of_node = 32000`, `max_runtime = 1440` and `braker3_image = $A/singularity_images/braker3_v3.1.1.sif`.

Orchestrator (`run_test_A.sb`). It only asks for the BAM files, so **only the alignment part** of BRAKER4 runs (`prepare_masked_genome` → `hisat2_index` → 21 × `hisat2_align`):

```bash
source $A/braker4_env.sh
cd $A/test_A_builtin_hisat2
export BRAKER4_CONFIG=$PWD/config.ini
snakemake -s $A/BRAKER4/Snakefile --workflow-profile $A/BRAKER4/profiles/weedlab_slurm --jobs 5 \
    output/AmaPa/hisat2_aligned/AZ7650001-trim.sorted.bam ...   # all 21 libraries
```

BRAKER4 derives the library ID from the R1 file name by removing `_R1`, so `AZ7650001-trim_R1.fq.gz` becomes `AZ7650001-trim.sorted.bam`.

Outputs: `output/AmaPa/hisat2_aligned/*.sorted.bam`. Timing: `benchmarks/AmaPa/hisat2/`. HISAT2 summaries: `logs/AmaPa/hisat2/`.

### Test B: files and commands

Index (`build_index.sb`, 16 CPUs, 32 GB):

```bash
singularity pull $A/singularity_images/braker3_v3.1.1.sif docker://teambraker/braker3:v3.1.1
singularity exec -B /mnt $SIF hisat2-build -p 16 <genome.fasta> $A/test_B_manual_hisat2/index/genome
```

Alignment (`align_array.sb`, array 1–21 with `%5`, 16 CPUs, 32 GB each):

```bash
LIB=$(printf "AZ7650%03d" $SLURM_ARRAY_TASK_ID)
T=$A/qc_trim/trimmed
hisat2 -x index/genome -1 $T/$LIB-trim_R1.fq.gz -2 $T/$LIB-trim_R2.fq.gz \
  -U $T/$LIB-trim_singles.fq.gz,$T/$LIB-unpaired1.fq.gz,$T/$LIB-unpaired2.fq.gz \
  --dta --max-intronlen 50000 -p 12 --summary-file logs/$LIB.summary.txt \
  | samtools sort -@ 4 -m 2G -T $A/tmp/B_$LIB -o bam/$LIB.sorted.bam
samtools index -c bam/$LIB.sorted.bam
```

Outputs: `bam/*.sorted.bam`. HISAT2 summaries: `logs/*.summary.txt`.

---

## Report

`$A/reports/alignment_report.sh` runs as job `19710457` once A and B are done. It writes:

- `$A/reports/alignment_test_A_vs_B.tsv`: one line per library and test, with wall time, CPU time, max RAM, input reads, overall alignment rate, mapped reads (`samtools flagstat`), % properly paired, and BAM size.
- `$A/reports/alignment_test_A_vs_B.md`: summary table (index build time, total wall and CPU hours, max RAM, total and mapped reads, mean alignment rate, BAM size, libraries OK) plus the start and end time of each test.

Test A timing comes from the Snakemake `benchmarks/` files. Test B timing comes from `sacct`.

**Results (2026-10-23).** Report: `$A/reports/alignment_test_A_vs_B.md` and `.tsv` (per library).

| | Test A (BRAKER4 built-in) | Test B (manual) |
|---|---|---|
| HISAT2 index | 2 min | 2 min |
| Wall time, all 21 alignments (5 at a time) | 52 min (incl. Snakemake overhead) | 45 min |
| Sum of wall time per library | 2.5 h | 2.4 h |
| Sum of CPU time | **15.2 h** | **22.4 h** |
| Max RAM per job | 8.0 GB | 10.1 GB |
| Input reads (HISAT2: pairs + unpaired) | 676 M pairs | 676 M pairs + 39 M unpaired |
| Overall alignment rate (mean of 21) | 77.6 % | 77.2 % |
| Properly paired (per library) | 56–75 % | **same to 0.01 %** |
| BAM total | 45.3 GB | 46.2 GB |
| Libraries OK | 21/21 | 21/21 |

**Conclusion: the two alignments are practically the same.**
- Properly paired % is identical in every library. Adding singles + unpaired reads (B) adds ~6 % more reads, but they are single-end and do not change the paired alignments.
- A's overall rate is 0.3–0.8 points higher only because the single-end reads in B align a bit worse and pull the mean down.
- `--max-intronlen 50000` made no visible difference.
- B used ~50 % more CPU time (more reads).
- **Decision (proposed): use BRAKER4's built-in alignment on the trimmed reads.** It is simpler, cheaper, and the BAMs are equivalent. Either set of BAMs can be reused in later runs via `bam_files`.
- Lowest libraries in both tests: AZ7650020 (61 %) and AZ7650017 (66–67 %), the same ones with the most adapter dimers.
- Note: the `mapped_reads` column in the report is from `samtools flagstat` "mapped", which counts **alignment records** (both mates + secondary alignments). That is why it is larger than the input read count. Use `overall_align_rate` and `properly_paired_pct` to compare.

Test A's first attempt failed: `tmpdir` in the profile needs inner quotes (`tmpdir: "'/path'"`), because Snakemake evaluates resource strings as Python. Fixed and resubmitted as `19722316` (52 min); the report was `19722317`.

---

## Softmasked genome (EDTA)

John put the EDTA outputs in `Weed_lab/Amaranthus/EDTA_out/` (2026-10-24):

| File | What it is |
|---|---|
| `...fasta.mod.EDTA.TEanno.gff3` | all annotated TEs (535,669 elements) |
| `...fasta.mod.EDTA.TEanno.sum` | summary: **48.4 % of the genome is TE** (helitron 10.9 %, Copia 8.0 %, Mutator 6.1 %, Gypsy 5.7 %, …) |
| `...fasta.mod.EDTA.TElib.fa` | TE library (11 MB) |
| `...fasta.mod.MAKER.masked` | **hard-masked** genome (TEs replaced by `N`), for MAKER |

**The `MAKER.masked` genome cannot be used for BRAKER.** It has 0 % lowercase and 18.9 % N (the original has 5.0 % N in gaps). So it is **hard-masked**, and only partially: EDTA's MAKER file masks with a low threshold, mostly long TEs. BRAKER needs a **softmasked** genome: repeats in lowercase, sequence kept.

So we built one from the original genome + `TEanno.gff3`, with **`bedtools maskfasta -soft`**. That is the standard tool for this: it lowercases every interval of the GFF3 and leaves the rest of the sequence unchanged.

Job `$A/genome/softmask_bedtools.sb` (SLURM `19808647`, 2 CPUs, 8 GB, **42 s**), container `quay.io/biocontainers/bedtools:2.31.1--h13024bc_3`:

```bash
singularity exec -B /mnt bedtools_2.31.1.sif bedtools maskfasta -soft \
    -fi /mnt/ufs18/rs-028/Weed_lab/Amaranthus/Amaranthus_palmeri.reference.genome.fasta \
    -bed /mnt/ufs18/rs-028/Weed_lab/Amaranthus/EDTA_out/Amaranthus_palmeri.reference.genome.fasta.mod.EDTA.TEanno.gff3 \
    -fo $A/genome/AmaPa.EDTA.softmasked.fa
```

Result: **`$A/genome/AmaPa.EDTA.softmasked.fa`** (md5 `2e64824710cfcd0f51c82c1883de669f`), 384,100,299 bp, 18 sequences, **46.63 % lowercase**. That is consistent with the 48.4 % TE of the non-N length in the `.sum`.

Checks (in the same job):
- same 18 sequence names, **in the same order** as the original genome (EDTA's own files put `Chr00A` first);
- same sequence as the original, ignoring case: no base changed;
- byte-identical (same md5) to a first version we made with a small Python script (`softmask_from_gff.py`). bedtools is kept as the official method.

---

## Run 1: BRAKER4, EDTA softmask + Illumina (built-in alignment) + OrthoDB

**Decided by John (2026-10-26):** start with the EDTA outputs, the Illumina data and BRAKER4's built-in alignment. STAR and Iso-Seq are compared later.

| | |
|---|---|
| Directory | `$A/run1_illumina_builtin/` |
| Genome | `$A/genome/AmaPa.EDTA.softmasked.fa` (`genome` and `genome_masked`, so BRAKER4 does not mask again) |
| RNA-seq | 21 trimmed pairs `$A/qc_trim/trimmed/<LIB>-trim_R1/R2.fq.gz` → BRAKER4 HISAT2 |
| Proteins | `$A/proteins/Viridiplantae.fa` (OrthoDB v12) |
| BUSCO | `embryophyta_odb12` |
| Mode (from the dry-run) | **ETP** (transcripts + proteins), genome pre-masked, 57 jobs |
| `config.ini` | example defaults, plus `cpus_per_task = 48`, `mem_of_node = 180000`, `max_runtime = 10080`, `braker3_image` = local `.sif` |
| Orchestrator | `run1.sb`, SLURM `19914622` (general-long, 7 days) |
| Limits | `--jobs 2 --max-threads 48` (≤ 96 CPUs at a time); `--set-resources hisat2_align:mem_mb=32000` |

The profile's `max-threads: 16` (set for the alignment tests) would cap GeneMark/AUGUSTUS at 16 threads, hence `--max-threads 48` on the command line.

**Results (2026-10-27).** Orchestrator `19914622` COMPLETED in **11 h 40 min** (2026-10-26 08:17 → 19:56). No errors, no reruns.

Outputs in `$A/run1_illumina_builtin/output/AmaPa/results/`: `braker.gtf/.gff3/.aa/.codingseq` (gz), `braker.longest.*`, `braker_utr.gtf`, `hintsfile.gff`, `gene_support.tsv`, `braker_report.html`, `quality_control/`.

| Gene set | |
|---|---|
| Genes | 24,442 |
| Transcripts | 29,665 (1.21 per gene) |
| Mean exons per transcript | 5.62 |
| Single-exon transcripts | 6,794 (22.9 %) |
| CDS length, mean / median | 1,340 / 1,101 bp |

| BUSCO `embryophyta_odb12` (n = 2026) | C | S | D | F | M |
|---|---|---|---|---|---|
| Genome (ceiling) | 98.8 % | 94.4 % | 4.4 % | 0.3 % | 0.9 % |
| **Predicted proteins** | **98.7 %** | 93.6 % | 5.0 % | 0.3 % | 1.0 % |

The annotation recovers 1999 of the 2001 BUSCOs present in the genome. For scale: the old MAKER annotation in `AmaPa_maker_out/` has 26,353 genes (not yet BUSCO'd with the same lineage).

AUGUSTUS training (`training_summary.txt`): GeneMark-ETP 30,783 predictions → 19,103 ETP training genes → 5,004 training + 300 test genes. Accuracy before optimization: nucleotide Sn 96.7 % / Sp 85.2 %, exon Sn 86.0 % / Sp 82.0 %.

Versions: BRAKER4 0.5.0-beta, GeneMark-ETP 1.02, AUGUSTUS 3.5.0, HISAT2 2.2.1, StringTie 2.2.1, TSEBRA 23ef205, BUSCO 6.1.0, compleasm 0.2.8.

**Note on EDTA:** Run 1 used the first EDTA outputs (softmask 46.6 %). John re-ran EDTA on 2026-10-27 with a new image and replaced the files in `EDTA_out/` (new `.sum`: 47.43 % TE vs 48.4 % before). He expects only slight differences. The softmasked genome has not been rebuilt from the new files yet.

---

## Iso-Seq: what the raw file contains (2026-10-26)

`isoseq_data/...ccs.bam`: **4,573,179 HiFi reads**, mean length ~1.6 kb (max 10.5 kb), read quality ~0.9997. Header: only `ccs` 6.3.0 (SMRT Link 11, Sequel II) was run, **no lima, no isoseq refine**.

Scan of the first 50,000 reads for known primers:

| Sequence | Found |
|---|---|
| NEB 5′ primer `GCAATGAAGTCGCAGGGTTGGG` | 86 % of reads (43 % each orientation) |
| Clontech 5′ primer | 0 % |
| 3′ primer `GTACTCTGCGTTGATACCACTGCTT` | 88 % |
| poly-A right before the 3′ primer | 94 % |
| primer in the middle of the read (concatemer) | 1.5 % |
| 16 bp before the 5′ primer | `TCACGTGCTCACTGTG` in almost every read. Its reverse complement `CACAGTGAGCACGTGA` follows the 3′ primer. |

Read structure: `[TCACGTGCTCACTGTG][NEB 5′] cDNA [polyA][3′ primer][CACAGTGAGCACGTGA]`. That is NEB kit primers plus what looks like **one symmetric PacBio barcode** (not yet matched to an official barcode name; ask John or the facility). lima needs these sequences as input (it does not discover primers). The `primers.fasta` for lima will be built from them. Check: lima should keep roughly the ~86 % of reads with primers.

Lima/refine are needed **only for Iso-Seq**. Illumina has no primers; its equivalent (adapter trimming) was done with fastp.

---

## Notes and things we noticed

- **Adapters were still in the reads** (Nextera, 9–60 % of reads). Now trimmed with fastp, see [Read QC and trimming](#read-qc-and-trimming).
- **Singles are only in test B.** That alone gives B slightly more mapped reads. Keep it in mind when reading the report.
- Read names look like `@AZ7650001:0` (renamed, no `/1` `/2`). HISAT2 pairs reads by file position, so this is fine.

---

## Waiting on

| What | From | Needed for |
|---|---|---|
| Iso-Seq library kit / primer sequences | John | `lima` + `isoseq refine` on the raw CCS BAM |

---

## Next steps

1. ~~Read the A vs B report and decide which BAMs to use.~~ Done: equivalent, use the built-in alignment.
2. Look through the MultiQC reports.
3. Iso-Seq: `lima` (with the kit primers) → `isoseq refine` → give BRAKER4 the FLNC reads (`isoseq_fastq`) or a BAM aligned with minimap2 (`isoseq_bam`).
4. BRAKER4 runs with the softmasked genome:
   - Illumina only;
   - Iso-Seq only;
   - Illumina + Iso-Seq (BRAKER4 runs two GeneMark-ETP instances and merges them).
5. Compare BUSCO (`embryophyta_odb12`) between runs, and against the MAKER annotation in `AmaPa_maker_out/`.
6. Write down how BRAKER4 differs from BRAKER3 (question 1).

---

## Log

**2026-10-23**
- John reorganized the inputs in `Weed_lab/Amaranthus/`.
- Cloned BRAKER4 and installed Snakemake 8.18.2 + SLURM plugin 2.6.0 in `$A/envs/braker4`. Fixed the pip keyring hang, the NVIDIA index, `~/.local` packages and the pandas pin (see [Installing BRAKER4](#installing-braker4)).
- Created the `weedlab_slurm` profile and fixed the 5-thread cap.
- Downloaded OrthoDB v12 Viridiplantae (job `19709899`, 4 min 51 s, 12,325,022 proteins).
- Chose BUSCO lineage `embryophyta_odb12` (`eudicots_odb12` does not exist).
- Submitted alignment tests A and B (`19710232`, `19710233`, `19710234`) and the report (`19710457`) on the **raw** reads.
- The index job failed after 30 min: the container could not open `/mnt/research/...` (symlink chain). Switched to the real path `/mnt/ufs18/rs-028/...`.
- John: reads must be adapter-trimmed (fastp) and checked (FastQC + MultiQC) before alignment. We confirmed 9–60 % of reads carry the Nextera adapter. Cancelled the raw-read A/B jobs before any alignment ran.
- Submitted QC/trimming (`19711758`), MultiQC (`19711759`), and A/B on trimmed reads (`19711762`–`19711764`) with the report (`19711765`).
- QC/trimming done in ~55 min: 968 M → 676 M pairs (69.8 %), the loss is almost all adapter dimers. Test B done (61–80 % alignment). Test A failed on profile `tmpdir` quoting, fixed, resubmitted (`19722316`, report `19722317`).

**2026-10-24**
- Test A finished (52 min). The A vs B report shows the alignments are practically identical (properly paired equal to 0.01 %, alignment rate 77.6 vs 77.2 %). B costs ~50 % more CPU. Proposed: use BRAKER4's built-in alignment.
- John added the EDTA outputs. `MAKER.masked` is hard-masked (N), so we built a softmasked genome from `TEanno.gff3`: `$A/genome/AmaPa.EDTA.softmasked.fa` (46.6 % softmasked). First made with a Python script, then redone with `bedtools maskfasta -soft` (job `19808647`, 42 s): byte-identical. bedtools is the official method.

**2026-10-26**
- Iso-Seq CCS BAM inspected: raw (`ccs` only). NEB primers + one symmetric barcode, inferred from the reads. lima + refine are still needed before using it.
- John: run BRAKER4 now with EDTA + Illumina (built-in alignment); STAR and Iso-Seq later.
- Run 1 submitted (`19914622`): ETP mode, 57 jobs, ≤ 96 CPUs.

**2026-10-27**
- Run 1 done (11 h 40 min): 24,442 genes / 29,665 transcripts, protein BUSCO C 98.7 % (genome 98.8 %).
- John replaced `EDTA_out/` with a re-run (new image, clean log; 47.43 % TE).
