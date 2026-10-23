# Figuring out: *Amaranthus palmeri* with BRAKER4

[← Figuring out](Figuring-Out)

**Status (2026-10-23):** BRAKER4 is installed in scratch. The OrthoDB protein set has been downloaded. Two RNA-seq alignment tests (A and B) are queued or running on SLURM. A report job compares them when both finish.

---

## Contents
- [Goal](#goal)
- [Where everything is](#where-everything-is)
- [Input data](#input-data)
- [Environment setup](#environment-setup)
- [Alignment tests A and B](#alignment-tests-a-and-b)
- [Report](#report)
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
4. Compare BUSCO between the runs.

We start with **question 2**, because it does not need the softmasked genome or the Iso-Seq primers.

---

## Where everything is

All work is in **scratch**. The `Weed_lab` research space is only **read** (inputs). Nothing is written there.

| What | Path |
|---|---|
| Inputs (read-only) | `/mnt/research/Weed_lab/Amaranthus/` |
| Work directory (`$A`) | `/mnt/gs21/scratch/dasilvaf/IWGC_annotation/Amaranthus/` |
| BRAKER4 clone | `$A/BRAKER4` (commit `6a5ee16`) |
| Python environment | `$A/envs/braker4` |
| Environment variables | `$A/braker4_env.sh` (load it with `source`) |
| Lab SLURM profile | `$A/BRAKER4/profiles/weedlab_slurm/config.yaml` |
| Container images | `$A/singularity_images/` (cache in `$A/singularity_cache`) |
| OrthoDB proteins | `$A/proteins/Viridiplantae.fa` |
| Test A | `$A/test_A_builtin_hisat2/` |
| Test B | `$A/test_B_manual_hisat2/` |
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
  tmpdir: "<A>/tmp"
```

- The default profile only binds `/home`. Without `/mnt/research` and `/mnt/gs21`, the containers cannot see the inputs.
- Without `cores`/`max-threads`, the dry-run on the dev node capped every job at **5 threads** (the dev node's limit). With them, the jobs get 16.
- `tmpdir` in scratch is needed because `samtools sort` and `merge_hints` write large temporary files.

### Protein evidence: OrthoDB v12 Viridiplantae

```bash
cd $A/BRAKER4 && bash scripts/download_orthodb.sh Viridiplantae $A/proteins
```

Submitted as SLURM job `19709899` (4 min 51 s). Result: `$A/proteins/Viridiplantae.fa`, 5.3 GB, **12,325,022 proteins**.

### BUSCO lineage

**`embryophyta_odb12`.** We checked the BUSCO data server: `eudicots_odb12` and `caryophyllales_odb12` **do not exist** (only `eudicots_odb10`, which is incompatible with BUSCO v6 used by BRAKER4). Available odb12 plant sets: `embryophyta_odb12`, `viridiplantae_odb12`.

---

## Alignment tests A and B

### What is being compared

Both tests use **HISAT2 from the same container** (`teambraker/braker3:v3.1.1`, saved as `$A/singularity_images/braker3_v3.1.1.sif`). So this is **not** HISAT2 vs another aligner. It compares **BRAKER4's automatic alignment** with **an alignment we control**.

| | **Test A: BRAKER4 aligns** | **Test B: we align** |
|---|---|---|
| Runs through | BRAKER4 rules `hisat2_index` + `hisat2_align` (Snakemake) | our own SLURM scripts |
| Reads | pairs R1/R2 only (BRAKER4 has no input for singles) | pairs **+ singles** |
| HISAT2 options | default + `--dta` | `--dta --max-intronlen 50000` |
| Output | one sorted BAM + `.csi` per library | one sorted BAM + `.csi` per library |
| Used in BRAKER by | automatic | the `bam_files` column of `samples.csv` (BRAKER4 then skips its own alignment) |
| CPUs | 5 jobs × 16 CPUs = 80 | array, 5 at a time × 16 CPUs = 80 |

**Why test B matters:** if its BAMs are good, every later BRAKER test (Illumina only, Illumina + Iso-Seq, …) can reuse them, instead of realigning 21 libraries each time.

**Genome:** both tests use the **unmasked** reference. HISAT2 ignores softmasking (lowercase), and the EDTA-masked genome should have the same sequence names, so the BAMs remain valid for BRAKER.

### SLURM jobs

| Job ID | Name | What it does | Depends on |
|---|---|---|---|
| `19710232` | `AmaPa_B_index` | pulls the BRAKER3 container to a `.sif`, builds the test B HISAT2 index | – |
| `19710233` (array 1–21, `%5`) | `AmaPa_B_align` | test B alignments | `19710232` OK |
| `19710234` | `AmaPa_testA` | test A Snakemake orchestrator | `19710232` OK (needs the `.sif`) |
| `19710457` | `AmaPa_report` | builds the A vs B report | end of `19710233` and `19710234` |

A and B run **at the same time**, each limited to 80 CPUs.

### Test A: files and commands

`$A/test_A_builtin_hisat2/samples.csv` (fastq paths shortened here):

```
sample_name,genome,genome_masked,protein_fasta,bam_files,fastq_r1,fastq_r2,sra_ids,varus_genus,varus_species,isoseq_bam,isoseq_fastq,busco_lineage,reference_gtf
AmaPa,<genome.fasta>,<genome.fasta>,,,<21 x -pairsR1.fq.gz, ':'-separated>,<21 x -pairsR2.fq.gz>,,,,,,embryophyta_odb12,
```

- `genome_masked` is set to the unmasked genome **on purpose**. Otherwise BRAKER4 would first run RepeatMasker, which we do not want for an alignment-only test.
- `config.ini` is a copy of `config.ini.example`, with `cpus_per_task = 16`, `mem_of_node = 32000`, `max_runtime = 1440` and `braker3_image = $A/singularity_images/braker3_v3.1.1.sif`.

Orchestrator (`run_test_A.sb`). It only asks for the BAM files, so **only the alignment part** of BRAKER4 runs (`prepare_masked_genome` → `hisat2_index` → 21 × `hisat2_align`):

```bash
source $A/braker4_env.sh
cd $A/test_A_builtin_hisat2
export BRAKER4_CONFIG=$PWD/config.ini
snakemake -s $A/BRAKER4/Snakefile --workflow-profile $A/BRAKER4/profiles/weedlab_slurm --jobs 5 \
    output/AmaPa/hisat2_aligned/AZ7650001-pairsR1.sorted.bam ...   # all 21 libraries
```

BRAKER4 derives the library ID from the R1 file name, so the outputs are called `AZ76500NN-pairsR1.sorted.bam`. The `R1` stays in the name because the file names have no `_R1` suffix.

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
hisat2 -x index/genome -1 $LIB-pairsR1.fq.gz -2 $LIB-pairsR2.fq.gz -U $LIB-singles.fq.gz \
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

**Results:** _to be added when the report is done._

---

## Notes and things we noticed

- **Adapters may still be in the reads.** The first read of `AZ7650001-pairsR1` contains the Nextera adapter `CTGTCTCTTATACACATCT`. HISAT2 soft-clips it, so alignment should not suffer much. **To ask John:** were the reads adapter-trimmed?
- **Singles are only in test B.** That alone gives B slightly more mapped reads. Keep it in mind when reading the report.
- Read names look like `@AZ7650001:0` (renamed, no `/1` `/2`). HISAT2 pairs reads by file position, so this is fine.

---

## Waiting on

| What | From | Needed for |
|---|---|---|
| Iso-Seq library kit / primer sequences | John | `lima` + `isoseq refine` on the raw CCS BAM |
| EDTA softmasked genome (same sequence names) | John | the real BRAKER4 runs |
| Were the Illumina reads adapter-trimmed? | John | interpreting the alignment results |

---

## Next steps

1. Read the A vs B report and decide which BAMs to use.
2. Iso-Seq: `lima` (with the kit primers) → `isoseq refine` → give BRAKER4 the FLNC reads (`isoseq_fastq`) or a BAM aligned with minimap2 (`isoseq_bam`).
3. BRAKER4 runs with the softmasked genome:
   - Illumina only;
   - Iso-Seq only;
   - Illumina + Iso-Seq (BRAKER4 runs two GeneMark-ETP instances and merges them).
4. Compare BUSCO (`embryophyta_odb12`) between runs, and against the MAKER annotation in `AmaPa_maker_out/`.
5. Write down how BRAKER4 differs from BRAKER3 (question 1).

---

## Log

**2026-10-23**
- John reorganized the inputs in `Weed_lab/Amaranthus/`.
- Cloned BRAKER4 and installed Snakemake 8.18.2 + SLURM plugin 2.6.0 in `$A/envs/braker4`. Fixed the pip keyring hang, the NVIDIA index, `~/.local` packages and the pandas pin (see [Installing BRAKER4](#installing-braker4)).
- Created the `weedlab_slurm` profile and fixed the 5-thread cap.
- Downloaded OrthoDB v12 Viridiplantae (job `19709899`, 4 min 51 s, 12,325,022 proteins).
- Chose BUSCO lineage `embryophyta_odb12` (`eudicots_odb12` does not exist).
- Submitted alignment tests A and B (`19710232`, `19710233`, `19710234`) and the report (`19710457`).
