# Figuring out: *Amaranthus palmeri* with BRAKER4

[← Figuring out](Figuring-Out)

**Status (2026-10-27).**
- **First annotation done:** `AmaPa.v3.gff3`, 24,442 genes, BUSCO 98.7 %. Made with BRAKER4 from Illumina RNA-seq and proteins (Run 1), then converted to IWGC format by the v3 pipeline.
- **Deliverable:** `Weed_lab/Amaranthus/AmaPa_v3_braker4_out/`.
- **Pipeline:** the v3 pipeline on `main` now runs EDTA → BRAKER4.
- **Next:** Iso-Seq (lima + refine), the STAR comparison, and a rerun with the new EDTA outputs.

---

## Summary of the tests

| # | Test | Result | Decision |
|---|---|---|---|
| 1 | [Read QC and trimming](#test-1-read-qc-and-trimming) | Nextera adapter in 20–70 % of reads; 968.3 M → 676.3 M pairs (69.8 %), losses are adapter dimers | trim with fastp before any alignment |
| 2 | [Alignment: BRAKER4 built-in vs manual HISAT2](#test-2-alignment-braker4-built-in-vs-manual-hisat2) | practically identical (properly paired equal to 0.01 %, 77.6 vs 77.2 %); manual costs 50 % more CPU | use BRAKER4's built-in alignment |
| 3 | [Soft-masking with EDTA](#test-3-soft-masking-with-edta) | `MAKER.masked` is hard-masked → unusable; bedtools soft-mask from `TEanno.gff3`: 46.6 % lowercase | bedtools `maskfasta -soft` is the method |
| 4 | [Run 1: BRAKER4, Illumina + proteins](#test-4-run-1-braker4-illumina--proteins) | 11 h 40 min; 24,442 genes; BUSCO 98.7 % (genome 98.8 %) | first AmaPa annotation |
| 5 | [IWGC format of Run 1 + phase bug](#test-5-iwgc-format-of-run-1-and-the-phase-bug) | `AmaPa.v3.gff3`; found and fixed a CDS-phase bug for 5′-partial models | fixed in `finalize_gff3.py` (also affects *P. minor*) |
| 6 | [BRAKER4 inside the v3 Snakefile](#test-6-braker4-inside-the-v3-snakefile) | generated BRAKER4 inputs identical to Run 1's; dry-runs OK | merged into `main` |
| 7 | [EDTA rule of the Snakefile](#test-7-edta-rule-of-the-snakefile) | Chr17A: 26 min, 1.2 GB, 21.99 % TE, soft-mask OK | EDTA replaces RepeatModeler/RepeatMasker |
| 8 | [Pre-processing script](#test-8-pre-processing-script) | identical to the manual trimming | trimming stays out of the Snakefile |
| 9 | [UTRs from BRAKER4](#test-9-utrs-from-braker4) | UTRs for 55 % of transcripts, with artefacts to clean | not in the GFF3 yet (proposed option) |
| 10 | [BUSCO gap: how far is 99 %?](#test-10-busco-gap-how-far-is-99-) | 9 BUSCOs complete in the genome but not in the annotation; only 3 lie outside BRAKER genes | non-overlapping Helixer genes can reach 98.8 % at most; 99 % needs fixing split/truncated BRAKER models |
| 11 | [Old vs new EDTA masking](#test-11-old-vs-new-edta-masking) | 97 % of masked bases shared; new masks 1 pt less; CDS masked 3.98 → 3.07 %; the 9 gap BUSCOs masked identically | re-running with the new EDTA is not expected to change BUSCO; worth it only for provenance / end-to-end test |
| 12 | [Iso-Seq: lima + isoseq refine](#test-12-iso-seq-lima--isoseq-refine) | AmaPa primer file (NEB primers + AmaPa barcode): 89.8 % full-length, 4.02 M FLNC with poly-A (87.9 %); the PhaMi primer file keeps 1.7 % | `AmaPa.flnc.bam` ready for BRAKER4 dual mode; barcode to be confirmed by Corteva |
| 13 | [Run 2: end-to-end Snakefile, EDTA + BRAKER4 dual](#test-13-run-2-end-to-end-snakefile-edta--braker4-dual) | ~26 h end-to-end (after a scheduler fix); 24,693 genes; BUSCO 98.7 % (same as Run 1); transcripts with both UTRs 52.6 → 63.7 % (v1 MAKER 55.4 %) | Snakefile works end-to-end with Iso-Seq; Iso-Seq improves UTRs, not BUSCO |

---

## Contents
- [Goal](#goal)
- [Where everything is](#where-everything-is)
- [Input data](#input-data)
- [Environment setup](#environment-setup)
- Tests 1–13 (table above)
- [Deliverable in Weed_lab](#deliverable-in-weed_lab)
- [Iso-Seq: what the raw file contains](#iso-seq-what-the-raw-file-contains)
- [Notes](#notes)
- [Open items and next steps](#open-items-and-next-steps)
- [Log](#log)

---

## Goal

Re-annotate *Amaranthus palmeri* (species code **AmaPa**) with **BRAKER4**, using Illumina RNA-seq and PacBio Iso-Seq as evidence. John's questions:

| Question | Status |
|---|---|
| 1. How is BRAKER4 different from BRAKER3? | partly answered: BRAKER4 is a Snakemake workflow with one container per tool, not one `braker.pl` ([Installing BRAKER4](#installing-braker4)); write-up pending |
| 2. Does BRAKER4's built-in alignment work as well as our own? | **yes**, test 2. STAR comparison pending |
| 3. How do we integrate the Iso-Seq reads? | raw CCS inspected, primers inferred; lima + refine pending |
| 4. Compare BUSCO between runs | Run 1 done; other runs and the MAKER annotation pending |

---

## Where everything is

Work is done in **scratch**. The `Weed_lab` research space holds the inputs and, once checked, the deliverables.

| What | Path |
|---|---|
| Inputs | `/mnt/research/Weed_lab/Amaranthus/` = real path **`/mnt/ufs18/rs-028/Weed_lab/Amaranthus/`** (use the real path inside containers) |
| **Deliverable** | **`Weed_lab/Amaranthus/AmaPa_v3_braker4_out/`** ([contents](#deliverable-in-weed_lab)) |
| Work directory (`$A`) | `/mnt/gs21/scratch/dasilvaf/IWGC_annotation/Amaranthus/` |
| BRAKER4 clone / environment / variables | `$A/BRAKER4` (commit `6a5ee16`) / `$A/envs/braker4` / `$A/braker4_env.sh` |
| Lab SLURM profile for BRAKER4 | `$A/BRAKER4/profiles/weedlab_slurm/config.yaml` |
| Container images | `$A/singularity_images/` (cache in `$A/singularity_cache`) |
| OrthoDB proteins | `$A/proteins/Viridiplantae.fa` |
| Test 1: QC and trimmed reads | `$A/qc_trim/` |
| Test 2: alignments | `$A/test_A_builtin_hisat2/`, `$A/test_B_manual_hisat2/`, report in `$A/reports/` |
| Test 3: soft-masked genomes | `$A/genome/` |
| Test 4: Run 1 | `$A/run1_illumina_builtin/` |
| Tests 5–6: v3 pipeline workdir for AmaPa | `$A/v3_structural/` |
| Test 7: EDTA rule test | `$A/edta_test/` |
| Test 8: pre-processing test | `$A/preprocessing_test/` |

---

## Input data

Reorganized by John in `Weed_lab/Amaranthus/`:

| File / folder | Content |
|---|---|
| `Amaranthus_palmeri.reference.genome.fasta` | 384.1 Mb, 18 sequences (`Chr01A`–`Chr17A`, `Chr00A`), 5 % N. **Not masked.** |
| `illumina_data/` | 72 GB. 21 libraries `AZ7650001`–`AZ7650021`, each with `-pairsR1.fq.gz`, `-pairsR2.fq.gz` and `-singles.fq.gz` |
| `isoseq_data/` | 4.6 GB. `Amaranthus_palmeri_AP351_IsoSeq_m64371e_230311_195251.ccs.bam` + `.pbi` (raw CCS) |
| `EDTA_out/` | EDTA TE annotation (first run 2026-10-24, replaced by a re-run on 2026-10-27) |
| `AmaPa_maker_out/` | earlier MAKER annotation `AmaPa_v01.0.gff` (26,353 genes), proteins, CDS |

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

| Problem | Cause | Fix |
|---|---|---|
| `pip install` hangs for 30+ min with no output | pip waits on the system **keyring** | `PIP_KEYRING_PROVIDER=disabled` |
| pip tries `pypi.ngc.nvidia.com` | user pip config has an NVIDIA `extra-index-url` | `PIP_CONFIG_FILE=/dev/null` |
| `import pandas` fails (missing `pytz`/`dateutil`) | python picks up an old pandas from `~/.local` | `PYTHONNOUSERSITE=1` |
| `ResolutionImpossible` on `pip install -r requirements.txt` | BRAKER4's `requirements.txt` pins `pandas==2.0.2`, but `snakemake-executor-plugin-slurm==2.6.0` (same file) does not accept it | install snakemake + plugin without the pandas pin |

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

- The default profile only binds `/home`. Without `/mnt/research` and `/mnt/gs21`, the containers cannot see the inputs.
- Without `cores`/`max-threads`, the dry-run on the dev node capped every job at **5 threads** (the dev node's limit).
- **`/mnt/research` does not work inside containers.** It is a symlink chain (`/mnt/research` → `/cvmfs/...` → `/gpfs/home/rs-028/...`) that does not exist in the container (`Error: could not open /mnt/research/...`). Use the real path from `readlink -f`: `/mnt/ufs18/rs-028/Weed_lab/...`.
- `tmpdir` in scratch is needed because `samtools sort` and `merge_hints` write large temporary files.

### Protein evidence and BUSCO lineage

- **OrthoDB v12 Viridiplantae:** `bash $A/BRAKER4/scripts/download_orthodb.sh Viridiplantae $A/proteins` (job `19709899`, 4 min 51 s) → `$A/proteins/Viridiplantae.fa`, 5.3 GB, **12,325,022 proteins**.
- **BUSCO lineage `embryophyta_odb12`:** `eudicots_odb12` and `caryophyllales_odb12` do not exist; `eudicots_odb10` is incompatible with BUSCO 6, which BRAKER4 uses. Available odb12 plant sets: `embryophyta_odb12`, `viridiplantae_odb12`.

---

## Test 1: Read QC and trimming

**Why.** We first aligned raw reads, which was a mistake. John pointed out that reads from the facility usually still carry adapters, so they should go through **fastp**, with **FastQC + MultiQC** to check them. The raw-read jobs were cancelled before any alignment ran.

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

`$A/qc_trim/multiqc.sb` writes `multiqc/raw/AmaPa_raw.html` and `multiqc/trimmed/AmaPa_trimmed.html`. Containers: `quay.io/biocontainers/fastp:1.4.0--h43da1c4_0`, `fastqc:0.12.1--hdfd78af_0`, `multiqc:1.35--pyhdfd78af_2`.

This is now packaged as [`pre_processing_IWGC.py trim`](Pre-processing) (test 8).

**Result (2026-10-23).**
- Runtime: 21 tasks of 6–12 min each, ~55 min in total; MultiQC 4 min; trimmed reads 52 GB.
- **968.3 M read pairs in → 676.3 M pass (69.8 %).** Almost all discarded reads are **adapter dimers** (pairs that are only adapter). Low quality, N and too-short reads are each ≤ 1.2 %.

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
- Six libraries (03, 05, 10, 11, 17, 20) have **many adapter dimers and high duplication (49–66 %)**, which points to low-input library prep. They lose about half their reads but keep 21–40 M pairs each.
- Base quality is fine everywhere (Q30 ≈ 98.4 % after trimming).

**Decision:** trim with fastp before any alignment.

---

## Test 2: Alignment: BRAKER4 built-in vs manual HISAT2

**Why.** John's question 2. If our own BAMs were better, every later BRAKER4 run could reuse them through the `bam_files` column of `samples.csv`.

**What is compared.** Both tests use **HISAT2 from the same container** (`teambraker/braker3:v3.1.1`). So this is not HISAT2 vs another aligner: it is **BRAKER4's automatic alignment** vs **an alignment we control**.

| | **Test A: BRAKER4 aligns** | **Test B: we align** |
|---|---|---|
| Runs through | BRAKER4 rules `hisat2_index` + `hisat2_align`, only those targets requested | our own SLURM array (`build_index.sb`, `align_array.sb`) |
| Reads (fastp-trimmed) | pairs only (BRAKER4 has no input for singles) | pairs **+ singles + fastp unpaired reads** |
| HISAT2 options | default + `--dta` | `--dta --max-intronlen 50000` |
| CPUs | 5 jobs × 16 | array, 5 at a time × 16 |

Both use the **unmasked** reference: HISAT2 ignores lowercase, so the BAMs stay valid for a soft-masked genome with the same sequence names. Test A sets `genome_masked` to the unmasked genome so BRAKER4 does not run RepeatMasker. BRAKER4 names each library after its R1 file without `_R1` (`AZ7650001-trim_R1.fq.gz` → `AZ7650001-trim.sorted.bam`).

Test B per library:

```bash
hisat2 -x index/genome -1 $T/$LIB-trim_R1.fq.gz -2 $T/$LIB-trim_R2.fq.gz \
  -U $T/$LIB-trim_singles.fq.gz,$T/$LIB-unpaired1.fq.gz,$T/$LIB-unpaired2.fq.gz \
  --dta --max-intronlen 50000 -p 12 --summary-file logs/$LIB.summary.txt \
  | samtools sort -@ 4 -m 2G -T $A/tmp/B_$LIB -o bam/$LIB.sorted.bam
samtools index -c bam/$LIB.sorted.bam
```

Jobs: QC/trimming `19711758`, MultiQC `19711759`, B index `19711762`, B align `19711763`, A `19722316` (the first A attempt `19711764` failed on the `tmpdir` quoting), report `19722317`. `$A/reports/alignment_report.sh` builds `alignment_test_A_vs_B.md` (summary) and `.tsv` (per library); A timing from Snakemake `benchmarks/`, B timing from `sacct`.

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

- Properly paired % is identical in every library. The extra single-end reads of B do not change the paired alignments; they align slightly worse, which pulls B's mean rate down.
- `--max-intronlen 50000` made no visible difference. B used ~50 % more CPU time (more reads).
- Lowest libraries in both: AZ7650020 (61 %) and AZ7650017 (66–67 %), the ones with the most adapter dimers.
- The report's `mapped_reads` (`samtools flagstat` "mapped") counts alignment records, including both mates and secondary alignments, so it is larger than the read count. Compare `overall_align_rate` and `properly_paired_pct` instead.

**Decision:** use BRAKER4's built-in alignment on the trimmed reads. **Still to do (John):** test C with STAR (`--outSAMstrandField intronMotif`).

---

## Test 3: Soft-masking with EDTA

**Why.** BRAKER needs a **soft-masked** genome (repeats in lowercase, sequence kept). John's EDTA outputs (2026-10-24, `EDTA_out/`):

| File | What it is |
|---|---|
| `...fasta.mod.EDTA.TEanno.gff3` | all annotated TEs (535,669 elements) |
| `...fasta.mod.EDTA.TEanno.sum` | summary: **48.4 % TE** (helitron 10.9 %, Copia 8.0 %, Mutator 6.1 %, Gypsy 5.7 %, …) |
| `...fasta.mod.EDTA.TElib.fa` | TE library (11 MB) |
| `...fasta.mod.MAKER.masked` | **hard-masked** genome for MAKER |

**`MAKER.masked` cannot be used for BRAKER.** It has 0 % lowercase and 18.9 % N (the original has 5.0 % N in gaps): hard-masked, and only with a low threshold (mostly long TEs).

**How.** `bedtools maskfasta -soft` lowercases every interval of the GFF3 and leaves the rest unchanged. Job `$A/genome/softmask_bedtools.sb` (SLURM `19808647`, 2 CPUs, 8 GB, **42 s**), container `quay.io/biocontainers/bedtools:2.31.1--h13024bc_3`:

```bash
bedtools maskfasta -soft -fi <genome.fasta> -bed <...EDTA.TEanno.gff3> -fo $A/genome/AmaPa.EDTA.softmasked.fa
```

**Result.** `$A/genome/AmaPa.EDTA.softmasked.fa` (md5 `2e64824710cfcd0f51c82c1883de669f`), 384,100,299 bp, 18 sequences, **46.63 % lowercase**, consistent with 48.4 % TE of the non-N length. Checks:
- same 18 sequence names, in the same order as the original genome (EDTA's own files put `Chr00A` first);
- same sequence as the original, ignoring case;
- byte-identical to a first version made with a small Python script (`softmask_from_gff.py`).

**Decision:** bedtools soft-masking is the method. It is now the `softmask` rule of the Snakefile (test 7).

**New EDTA (2026-10-27).** John re-ran EDTA with a new image and replaced `EDTA_out/`. The new `.sum` gives 47.43 % TE, against 48.4 % before. Soft-masked with bedtools: `$A/genome/AmaPa.EDTA_20261027.softmasked.fa`, 45.69 % of all bases, 48.09 % of non-N. **Run 1 used the first EDTA.**

---

## Test 4: Run 1: BRAKER4, Illumina + proteins

**Why.** John (2026-10-26): "use the EDTA outputs, the Illumina data, and built-in alignment and see how it goes". STAR and Iso-Seq come later.

| | |
|---|---|
| Directory | `$A/run1_illumina_builtin/` |
| Genome | `$A/genome/AmaPa.EDTA.softmasked.fa` (as `genome` and `genome_masked`, so BRAKER4 does not mask again) |
| RNA-seq | 21 trimmed pairs `$A/qc_trim/trimmed/<LIB>-trim_R1/R2.fq.gz` → BRAKER4 HISAT2 |
| Proteins | `$A/proteins/Viridiplantae.fa` (OrthoDB v12) |
| BUSCO | `embryophyta_odb12` |
| Mode | **ETP** (transcripts + proteins), genome pre-masked, 57 jobs |
| `config.ini` | example defaults, plus `cpus_per_task = 48`, `mem_of_node = 180000`, `max_runtime = 10080`, `braker3_image` = local `.sif` |
| Orchestrator | `run1.sb`, SLURM `19914622`: `--jobs 2 --max-threads 48` (≤ 96 CPUs at a time), `--set-resources hisat2_align:mem_mb=32000` |

The profile's `max-threads: 16` (from test 2) would cap GeneMark/AUGUSTUS at 16 threads, hence `--max-threads 48`.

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

**About the BUSCO number.** BUSCO looks for 2,026 genes expected in single copy in all land plants, in the proteins it is given. It does not compare two annotations. The genome BUSCO searches the assembly directly and is the ceiling. BUSCO says nothing about false genes (TE ORFs, fragments) or the exact structure of the other ~22 k genes. The old MAKER annotation (`AmaPa_v01.0`, 26,353 genes) has **not** been BUSCO'd with the same lineage yet.

---

## Test 5: IWGC format of Run 1 and the phase bug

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

---

## Test 6: BRAKER4 inside the v3 Snakefile

**Why.** Run the whole annotation from the v3 pipeline instead of by hand.

**How.** New options in `structural/` (now on `main`, commit `520a7ab`):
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
  - with John's EDTA via `te_annotation_gff`: 8 jobs (no `edta`).
- A real end-to-end BRAKER4 run through the Snakefile has **not** been done yet. The natural test is the rerun with the new EDTA outputs.

---

## Test 7: EDTA rule of the Snakefile

**Why.** John: EDTA should replace RepeatModeler/RepeatMasker in the Snakefile, following his commands in `Weed_lab/projects/Run_EDTA/02_scripts/run_cmd.sb`, but without hardcoded inputs.

**How.** Rule `edta`, with options from the config (`edta_species`, `edta_cds`, `edta_sensitive`, `edta_threads`):

```bash
EDTA.pl --genome inputs/<fasta_file> --species others --step all [--cds inputs/<edta_cds>] \
        --anno 1 --evaluate 0 --sensitive 0 --overwrite 1 --threads 8
```

The `softmask` rule then runs bedtools with `*.mod.EDTA.TEanno.gff3`. It first checks that every sequence in the GFF exists in the genome, because EDTA may shorten names longer than 15 characters.

**Image.** John's `Run_EDTA/images/EDTA_1.9.6.sif` = `quay.io/biocontainers/edta:1.9.6` + GNU grep/sed/gawk/findutils. The other image there, `EDTA_v1.9.6.sif`, has busybox `grep` and fails ("wrong built-in grep"). In the pipeline it is `images/EDTA.sif`, the name John suggested.

**Test.** `$A/edta_test/`, job `20002255`: Chr17A only (15.1 Mb), `--cds` = MAKER CDS of AmaPa, 8 threads.

| | |
|---|---|
| Runtime / peak RAM | **26 min / 1.2 GB** |
| TE (EDTA summary) | 21.99 % |
| Soft-masked by bedtools | 3,233,169 / 15,149,072 bp (21.3 %) |
| Outputs | `edta_outputs/Chr17A.fa.mod.EDTA.TEanno.gff3`, `.TElib.fa`, `.TEanno.sum`; `masking_outputs/Chr17A.fa.softmask.fasta` |

The TE % is lower than for the whole genome because the TE library was built from 15 Mb only. The test checks the rule, not the masking level.

John's whole-genome AmaPa run (`AmaPa_EDTA-19912043`): **15 h 54 min, 8 CPUs, 21 GB RAM**, 47.43 % TE.

---

## Test 8: Pre-processing script

**Why.** Decision with the user: trimming is **not** part of the Snakefile. It is a separate script, [`preprocessing/pre_processing_IWGC.py trim`](Pre-processing), that runs FastQC → fastp → FastQC → MultiQC and writes `trimming_summary.tsv`.

**Test.** Library AZ7650001, 16 threads, inputs given through the symlinked `/mnt/research/...` path:
- job `20001961`: 5.5 min;
- final version, job `20003876`: 5.2 min.

The result is **identical to test 1's manual trimming**: 27,237,546 → 23,901,918 pairs, with the same base count, adapter-trimmed reads (15,332,626) and filter counts (6,074,836 adapter dimers, 591,648 too short, …). The symlinked path works because the script binds real paths.

---

## Test 9: UTRs from BRAKER4

**Why.** `AmaPa.v3.gff3` has no UTRs (exons = CDS). Gene finders predict only the coding region.

**How BRAKER4 adds UTRs.** Rule `add_utr` → `stringtie2utr.py` (K. Hoff):
- it takes the StringTie assembly made inside GeneMark-ETP from the Illumina BAMs;
- for each BRAKER transcript, it looks for a StringTie transcript with the **same intron chain** (single-exon genes: overlap);
- it copies that transcript's ends as UTRs, capped at 5 kb.

The result is a separate file, `braker_utr.gtf`. `braker.gtf` stays CDS-only, because the ends of short-read assemblies are imprecise (coverage drops, read-through into neighbours).

**Result on Run 1:**
- **16,212 / 29,665 transcripts (55 %)** got a UTR: 15,842 a 5′ UTR, 15,975 a 3′ UTR. Median segment length: 131 bp (5′), 266 bp (3′).
- Artefacts to clean:
  - 29,677 "3′ UTR" features that are exactly the 3-bp stop codon;
  - 324 UTR segments overlapping the CDS or stop;
  - `exon` lines not extended over the UTRs.

**Proposed (not done):** an `add_utrs` option.
- `finalize_gff3.py` would read `braker_utr.gtf`, drop the artefacts, build exons = CDS + UTR, and write `five_prime_UTR`/`three_prime_UTR` features.
- The CDS, proteins and gene numbering stay unchanged (numbering by CDS position).
- Iso-Seq (full-length transcripts) should give much better UTRs.

---

## Test 10: BUSCO gap: how far is 99 %?

**Why.** John wants complete BUSCOs at 99 %, possibly by adding Helixer models where BRAKER has no gene. Before running Helixer: which BUSCOs are missing from the annotation, and could Helixer fill them?

**How.** BUSCO 6.1.0 `-m genome` (miniprot) on the soft-masked genome, again, because BRAKER4 keeps only the summary (job `20009847`, 32 CPUs, 7 min). Each BUSCO compared between genome and `AmaPa.v3` proteins (`full_table.tsv`, duplicated counted as complete). Files: `$A/busco_gap/` (`cmp.tsv`, `loci.txt`).

**Result.** 99.0 % = 2,006 of 2,026 (2,005 rounds to 99.0 %). The annotation has 1,999 (98.7 %), the genome 2,001 (98.8 %; compleasm 2,003).

| Genome → annotation | BUSCOs |
|---|---|
| complete → complete | 1,992 |
| complete → fragmented | 4 |
| complete → missing | 5 |
| fragmented/missing → complete | 7 |
| fragmented/missing in both | 18 (15 missing in both) |

- Upper bound if all 9 genome-complete BUSCOs were annotated: 2,008 (99.1 %).
- Where the 9 lie (genome BUSCO locus vs `AmaPa.v3` genes):

| BUSCO | Locus | Annotation | Overlapping v3 genes |
|---|---|---|---|
| 1280416at3193 | Chr14A:779,223-781,025 (−) | missing | none |
| 1336069at3193 | Chr07A:2,471,597-2,482,745 (−) | missing | none |
| 201289at3193 | Chr02A:19,862,446-19,873,546 (−) | missing | none |
| 1345216at3193 | Chr03A:6,031,875-6,077,072 (−) | missing | `g047240` (1.1 kb inside the locus) |
| 182010at3193 | Chr04A:24,521,341-24,522,526 (+) | missing | `g074300` (5.9 kb, spans the locus) |
| 1285362at3193 | Chr06A:19,914,097-19,914,923 (−) | fragmented | `g102860` |
| 1307661at3193 | Chr09A:4,071,989-4,092,036 (+) | fragmented | `g138670` + `g138680`: split gene |
| 1338165at3193 | Chr07A:8,074,827-8,079,254 (−) | fragmented | `g113280` (truncated) |
| 1339908at3193 | Chr13A:14,176,840-14,199,681 (+) | fragmented | `g191910`…`g191940`: split gene |

**Conclusion.**
- Adding only gene models that do not overlap a BRAKER gene (`agat_sp_complement_annotations.pl`) can recover **at most 3** → 2,002 = **98.8 %**.
- The other 6 need **replacing** wrong BRAKER models (split or truncated genes), not adding new ones.
- So 99 % is just above what the assembly supports (genome BUSCO 98.8 %).

**Note on `Run_Helixer/02_scripts/integrate_results.sb`.** `agat_sp_complement_annotations.pl` adds whole Helixer **genes** whose CDS do not overlap a reference CDS; it does not transfer UTRs to reference genes. In `LolRi_v01.0_final.gff3`: 48,588 `IWGC_v1` genes (with their own 12,786 5′ UTRs) + **43,377 `Helixer` genes**, and all `Helixer` UTRs are on those added genes.

---

## Test 11: Old vs new EDTA masking

**Why.** John replaced `EDTA_out/` with a re-run (same EDTA 1.9.6, new image, clean log). `AmaPa.v3` used the first run. Would re-annotating with the new one help?

**How.** Base-by-base comparison of the two bedtools soft-masked genomes (`genome/AmaPa.EDTA.softmasked.fa` vs `genome/AmaPa.EDTA_20261027.softmasked.fa`), over non-N bases, the `AmaPa.v3` CDS and the CDS of the 9 gap BUSCOs of test 10 (miniprot models from the genome BUSCO). Scripts and output: `$A/edta_compare/` (`compare_mask.py`, `busco_loci_mask.py`).

**Result.**

| | Old EDTA | New EDTA |
|---|---|---|
| Soft-masked, % of non-N (365.0 Mb) | 49.08 % | 48.09 % |
| Masked in both | 47.65 % | |
| Masked only in this run | 1.43 % (5.2 Mb) | 0.44 % (1.6 Mb) |
| `AmaPa.v3` CDS bases masked (33.4 Mb) | 3.98 % | 3.07 % |
| Genes with ≥ 50 % of CDS masked | 716 | 627 (127 leave, 38 enter) |
| Genes with ≥ 80 % of CDS masked | 394 | 374 (49 leave, 29 enter) |

- The 9 gap BUSCOs: identical masking in both runs. 7 are 0–19 % masked; **2 are 100 % masked in both** (`201289at3193`, `1338165at3193`): EDTA calls real conserved genes TEs.

**Conclusion.** The two runs are almost the same. The new one masks slightly less, and less of the CDS. A re-run could change some of the ~165 genes whose masking changed, but BUSCO is not expected to move. Reasons to re-run anyway: the annotation would match the EDTA kept in Weed_lab, and it is the first end-to-end Snakefile test.

---

## Test 12: Iso-Seq: lima + isoseq refine

**Why.** The Iso-Seq BAM is raw CCS (see [Iso-Seq: what the raw file contains](#iso-seq-what-the-raw-file-contains)). lima removes the primers/barcode and orients the reads; `isoseq refine` trims poly-A and removes concatemers → FLNC reads, the input for BRAKER4.

**Primer file.** John suggested the PhaMi file `Phalaris_minor/inputs/Mplex_NEBNext_cDNA_primers_AO062_P1.fa`: same NEB kit, but its 3′ entry is barcode bc1001 + 3′ primer (`AO0620001_dT_bc1001_3p`). Count in the first 50,000 AmaPa reads:

| Sequence | Reads (fwd + revcomp) |
|---|---|
| NEB 5′ primer `GCAATGAAGTCGCAGGGTTG` | 22,101 + 21,807 |
| 3′ primer `AAGCAGTGGTATCAACGCAGAGT` | 21,893 + 22,465 |
| PhaMi barcode bc1001 `CACATATCAGAGTGCG` | 0 + 0 |
| AmaPa barcode `TCACGTGCTCACTGTG` | 27,061 + 31,167 |

So `$A/isoseq/primers_AmaPa.fasta` = same layout, AmaPa barcode:
```
>NEB_5p
GCAATGAAGTCGCAGGGTTG
>AmaPa_dT_bc_3p
TCACGTGCTCACTGTGAAGCAGTGGTATCAACGCAGAGT
```
The barcode was inferred from the reads; John asked Corteva for the official barcode sequences (2026-10-28).

**How.** `$A/isoseq/lima_refine.sb` (32 CPUs; lima 26.2.1 and isoseq 26.2.0 from biocontainers, `singularity_images/`):
```
lima --isoseq -j 32 ccs.bam primers_AmaPa.fasta AmaPa.fl.bam
isoseq refine -j 32 --require-polya AmaPa.fl.NEB_5p--AmaPa_dT_bc_3p.bam primers_AmaPa.fasta AmaPa.flnc.bam
```
Tested first on 100,000 reads (`test100k/`), then the full BAM (`full/`, job `20053153`).

**Result.**

| | 100k test | Full BAM |
|---|---|---|
| CCS reads | 100,027 | 4,573,179 |
| Full-length (lima) | 89,792 (89.8 %) | 4,105,832 (89.8 %) |
| FLNC (no concatemer) | 89,139 | 4,070,016 (89.0 %) |
| **FLNC with poly-A** | 88,019 (88.0 %) | **4,021,352 (87.9 %)** |
| Time | 17 s | lima 3.6 min + refine 1 min |

- Control: lima with the PhaMi file on the same 100k reads keeps **1.72 %** (vs 89.8 %), so the barcode matters.
- Reads lost by lima are mostly 5′–5′ / 3′–3′ pairs and reads with a low end score, as expected.

**Output:** `$A/isoseq/full/AmaPa.flnc.bam` (4.3 GB). Next: BRAKER4 dual mode (Illumina + Iso-Seq + proteins), compared with Run 1.

---

## Test 13: Run 2: end-to-end Snakefile, EDTA + BRAKER4 dual

**Why.** Two open items in one run:
- the first **end-to-end** run of the v3 Snakefile (EDTA → soft-mask → BRAKER4 → GFF3 → BUSCO); Run 1 used BRAKER4 outside the Snakefile;
- **Iso-Seq**: BRAKER4 dual mode (Illumina + Iso-Seq + proteins), which should give better UTRs and maybe recover some gap BUSCOs (test 10).

**Pipeline change (Iso-Seq in `predictor: braker4`).** BRAKER4 takes unaligned Iso-Seq reads in the `isoseq_fastq` column of `samples.csv` and aligns them with minimap2 (`splice:hq`) itself.
- `isoseq_reads` (in `inputs/`) now also works with `braker4`. Rule `isoseq_fasta` converts the FLNC BAM to `braker_inputs/isoseq_reads.fa.gz` (kept, not temp, so BRAKER4 can resume).
- `braker4_setup.py --isoseq` fills `isoseq_fastq`. With RNA-seq this selects BRAKER4's **dual** mode. In this BRAKER4 version (`6a5ee16`), dual mode is **one** GeneMark-ETP run with both data types:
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
| `edta_cds` | MAKER `Amaranthus_palmeri_reference.cds.fa` (same as John's `Run_EDTA`) |
| `isoseq_reads` | `AmaPa.flnc.bam` (test 12, 4.02 M FLNC) |
| `rnaseq_dir` | `$A/qc_trim/trimmed` (21 libraries, test 1) |
| `protein_files` | `Viridiplantae.fa` (OrthoDB v12) |
| BRAKER4 | 2 jobs × 48 CPUs, `mem_of_node` 180000 |

Submitted 2026-10-28 13:23 (orchestrator job `20054326`). Expected: EDTA ~16 h + BRAKER4 ~12–15 h.

**Attempt 1 (`20054326`).**
- `protein_db`, `isoseq_fasta` (4,021,352 reads), EDTA and the soft-mask all finished.
  - EDTA ran from 13:29 to 04:13, **14 h 44 min**, with 47.51 % TE, against 47.43 % in John's re-run.
- The `braker` rule failed at once, before submitting any job. BRAKER4 reported `Mode: DUAL` with the right evidence, then stopped with `ModuleNotFoundError: No module named 'pkg_resources'`.
- Cause:
  - The v3 orchestrator runs in the `iwgc` env, which has the `cbc` solver on PATH. So BRAKER4's Snakemake (8.27.1, `envs/braker4`) picked the ILP job scheduler.
  - That scheduler imports `stopit`, which imports `pkg_resources`. `pkg_resources` no longer exists in setuptools 84.
  - Run 1 ran BRAKER4 outside the `iwgc` env: with no `cbc`, Snakemake fell back to the greedy scheduler (the harmless "PULP_CBC_CMD Not Available" message). Test 6 was only a dry-run, so it did not catch this.
- **Fix:** the Snakefile now calls BRAKER4's Snakemake with `--scheduler greedy`. A dry-run confirms the resume starts at `braker`; EDTA is not rerun.

**Attempt 2:** resumed 2026-10-29 10:35 (orchestrator job `20099005`).

**Result.** Attempt 2 finished on 2026-10-29 at 21:51.

Durations:
- EDTA: 14 h 44 min;
- `braker` rule: 10:27 → 21:41, **11 h 14 min**, of which GeneMark-ETP took 5 h 05 min;
- finalize + BUSCO: 10 min.

Without the failed attempt, end-to-end time is about **26 h**.

Run 2 = new EDTA mask + Iso-Seq. Run 1 = old EDTA mask, Illumina only.

| | Run 1 | Run 2 |
|---|---|---|
| Genes / mRNAs | 24,442 / 29,665 | **24,693 / 29,353** |
| Exons per mRNA | 5.62 | 5.52 |
| Single-exon mRNAs | 22.9 % | 22.9 % |
| Median protein length | 367 aa | 365 aa |
| Proteins not starting with M | 11 | 6 |
| AUGUSTUS accuracy (weighted) | 78.0 % | 78.3 % (nucleotide Sp 85.5 → 89.3 %) |
| **BUSCO C** | **98.7 %** (S 93.6, D 5.0, F 0.3, M 1.0) | **98.7 %** (S 93.5, D 5.1, F 0.3, M 1.0) |

UTRs, from `braker_utr.gtf` (not yet in the GFF3). The test 9 artefacts are excluded: the ~29.7 k "3′ UTR" features that are only the stop codon, and UTR segments that overlap the CDS. v1 = MAKER `AmaPa_v01.0.gff`.

| | v1 (MAKER) | Run 1 | Run 2 |
|---|---|---|---|
| mRNAs | 24,873 | 29,665 | 29,353 |
| With any UTR | 15,196 (61.1 %) | 16,210 (54.6 %) | **19,143 (65.2 %)** |
| With 5′ **and** 3′ UTR | 13,774 (55.4 %) | 15,599 (52.6 %) | **18,687 (63.7 %)** |
| With 5′ UTR (median length) | 14,057 (56.5 %; 126 bp) | 15,838 (53.4 %; 166 bp) | 18,900 (64.4 %; 163 bp) |
| With 3′ UTR (median length) | 14,913 (60.0 %; 315 bp) | 15,971 (53.8 %; 290 bp) | 18,930 (64.5 %; 325 bp) |

**The 9 gap BUSCOs of test 10:**
- Run 2 recovers **2**: 182010 (was missing) and 1307661 (was fragmented). They are now complete.
- Run 2 loses 2 others: they are complete in the genome and in Run 1, but missing in Run 2.
- The net change is 0, so BUSCO stays at 98.7 %.
- Taking the union of complete BUSCOs from Run 1 and Run 2 would give 2,001, which is 98.8 %, the genome's own value.

**Conclusions.**
1. The end-to-end v3 Snakefile works with EDTA + BRAKER4 dual mode, after the `--scheduler greedy` fix.
2. Iso-Seq does not change BUSCO or gene structure much, as expected for a gene set that already matches the genome ceiling.
3. Iso-Seq improves the UTRs:
   - +11 points of transcripts with both UTRs (52.6 → 63.7 %);
   - Run 2 is above v1 (55.4 %);
   - UTR lengths change little (3′ median 290 → 325 bp).
   - (A first count, corrected the same day, had included the stop-codon artefacts and wrongly reported a 3′ median of 70 → 230 bp.)
4. Iso-Seq is worth using whenever UTRs go into the final GFF3 (the add_utrs option from test 9).

Outputs: `$A/v3_structural_run2/final_outputs/`, `busco_outputs/`, `braker4_run/output/AmaPa/results/`.

---

## Deliverable in Weed_lab

**`Weed_lab/Amaranthus/AmaPa_v3_braker4_out/`** (556 MB, group `Weed_lab`, `README.md` + `md5sums.txt`):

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

**`Weed_lab/Amaranthus/AmaPa_isoseq_flnc/`** (4.1 GB, test 12; `README.md` + `md5sums.txt`):

| File / folder | Content |
|---|---|
| `AmaPa.flnc.bam` (+ `.pbi`) | 4,021,352 FLNC reads with poly-A: the Iso-Seq input of Run 2 |
| `lima/`, `refine/` | lima summary + counts, refine filter summary |
| `run_config/` | `primers_AmaPa.fasta`, `lima_refine.sb`, job log |

---

## Iso-Seq: what the raw file contains

`isoseq_data/...ccs.bam`: **4,573,179 HiFi reads**, mean length ~1.6 kb (max 10.5 kb), read quality ~0.9997. Header: only `ccs` 6.3.0 (SMRT Link 11, Sequel II) was run, **no lima, no isoseq refine**.

Scan of the first 50,000 reads:

| Sequence | Found |
|---|---|
| NEB 5′ primer `GCAATGAAGTCGCAGGGTTGGG` | 86 % of reads (43 % each orientation) |
| Clontech 5′ primer | 0 % |
| 3′ primer `GTACTCTGCGTTGATACCACTGCTT` | 88 % |
| poly-A right before the 3′ primer | 94 % |
| primer in the middle of the read (concatemer) | 1.5 % |
| 16 bp before the 5′ primer | `TCACGTGCTCACTGTG` in almost every read; its reverse complement `CACAGTGAGCACGTGA` follows the 3′ primer |

- **Read structure:** `[TCACGTGCTCACTGTG][NEB 5′] cDNA [polyA][3′ primer][CACAGTGAGCACGTGA]`.
- **Barcode:** this is NEB kit primers plus what looks like one symmetric PacBio barcode. The barcode is not yet matched to an official name.
- **lima:** it needs these sequences as input (it does not discover primers), so a `primers.fasta` will be built from them. lima should keep roughly the ~86 % of reads that carry the primers.
- **Illumina:** lima and refine are for Iso-Seq only. Illumina has no primers; its equivalent step (adapter trimming) was test 1.

---

## Notes

- Read names look like `@AZ7650001:0` (renamed, no `/1` `/2`). HISAT2 pairs reads by file position, so this is fine.
- The 6 low-input libraries align worst (test 2) and lose the most reads (test 1), but each still keeps 21–40 M pairs.

---

## Open items and next steps

| Item | Status |
|---|---|
| Iso-Seq: lima → isoseq refine → FLNC | done (test 12); Iso-Seq wired into `braker4` mode (test 13) |
| BRAKER4 Illumina + Iso-Seq run, compared with Run 1 (BUSCO, gene counts, UTRs) | running (test 13) |
| Test C: STAR alignment vs BRAKER4's HISAT2 | John's plan |
| First end-to-end Snakefile run (EDTA run by the pipeline) | running (test 13) |
| Helixer on AmaPa (GPU, `Run_Helixer`), then: which of the 9 gap BUSCOs (test 10) its models recover, and how many non-overlapping models pass filters (length, exon size, TE overlap, evidence) | proposed |
| BUSCO of the MAKER annotation `AmaPa_v01.0` with `embryophyta_odb12` / BUSCO 6.1.0 | proposed |
| `add_utrs` option (test 9) | proposed |
| Regenerate `PhaMi.v3.gff3` with the phase fix | to decide |
| Functional annotation of `AmaPa.v3` | not started |
| Confirm the Iso-Seq barcode name with John / the facility | optional |
| Write up BRAKER4 vs BRAKER3 (question 1) | pending |

---

## Log

**2026-10-23**
- John reorganized the inputs in `Weed_lab/Amaranthus/`.
- Installed BRAKER4 (Snakemake 8.18.2 + SLURM plugin 2.6.0); fixed the pip keyring hang, NVIDIA index, `~/.local` packages and the pandas pin. Created the `weedlab_slurm` profile.
- OrthoDB v12 Viridiplantae downloaded (job `19709899`). BUSCO lineage `embryophyta_odb12`.
- Alignment tests first submitted on **raw** reads; the index failed on the `/mnt/research` symlink path. John: trim first. Raw-read jobs cancelled.
- Test 1 (QC/trimming, ~55 min) done. Test B done. Test A failed on profile `tmpdir` quoting, fixed, resubmitted.

**2026-10-24**
- Test A done (52 min). Test 2 conclusion: alignments practically identical; use BRAKER4's built-in alignment.
- John added the EDTA outputs. Test 3: soft-masked genome with bedtools (42 s).

**2026-10-26**
- Iso-Seq CCS BAM inspected: raw; NEB primers + one symmetric barcode inferred from the reads.
- John: run BRAKER4 with EDTA + Illumina (built-in alignment). Run 1 submitted (`19914622`) and done in 11 h 40 min.

**2026-10-27**
- Test 4 results: 24,442 genes, BUSCO 98.7 % (genome 98.8 %).
- John replaced `EDTA_out/` with a re-run (new image, 47.43 % TE).
- v3 Snakefile adapted to BRAKER4 (test 6). `AmaPa.v3.gff3` generated from Run 1 (test 5). Phase bug found and fixed.
- Trimming moved to `pre_processing_IWGC.py` (test 8). EDTA replaces RepeatModeler/RepeatMasker in the Snakefile (test 7).
- UTRs in `braker_utr.gtf` analysed (test 9).
- Pipeline merged into `main` (`520a7ab`). Deliverable copied to `Weed_lab/Amaranthus/AmaPa_v3_braker4_out/`.
- Test 10: genome BUSCO rerun (`20009847`, 7 min); 9-BUSCO gap analysed, only 3 outside BRAKER genes.
- Test 11: old vs new EDTA soft-masking compared; nearly identical, gap BUSCOs unaffected.

**2026-10-28**
- AmaPa Iso-Seq BAM confirmed in `isoseq_data/`. PhaMi primer file has the wrong barcode for AmaPa; AmaPa primer file built. Test 12: lima + refine → 4.02 M FLNC reads (87.9 %) in ~5 min. John asked Corteva for the barcodes.
- Iso-Seq wired into the `braker4` mode of the Snakefile. Test 13 (Run 2: end-to-end, EDTA + BRAKER4 dual) submitted (`20054326`).
- Weed_lab organized for John: `AmaPa_isoseq_flnc/` (FLNC BAM, lima/refine reports, primers) and `AmaPa_v3_braker4_out/analyses/` (tests 10, 11); READMEs and md5sums updated.

**2026-10-29**
- Run 2: EDTA finished (14 h 44 min). The BRAKER4 step failed: the `iwgc` env's `cbc` made BRAKER4's Snakemake use the ILP scheduler, which needs `pkg_resources` (gone in setuptools 84). Fixed with `--scheduler greedy` in the Snakefile; resumed (`20099005`).
- BRAKER4 dual mode checked in the code: one combined GeneMark-ETP run (Iso-Seq BAM via `--long_bam`, StringTie `--mix`), not two runs merged; corrected in test 13 and `braker4_setup.py`. Run 2 at 64/84 BRAKER4 steps at 18:50 (GeneMark-ETP 5 h 05 min; AUGUSTUS optimization running).

**2026-10-30**
- Run 2 done (finished 2026-10-29 21:51): 24,693 genes, BUSCO 98.7 %. 2 gap BUSCOs recovered and 2 others lost. Transcripts with both UTRs 63.7 % (Run 1: 52.6 %; v1 MAKER: 55.4 %), counted without the stop-codon artefacts.
