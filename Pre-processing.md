# Pre-processing: RNA-seq trimming

Script: [`preprocessing/pre_processing_IWGC.py`](https://github.com/danifilho/IWGC_annotation_v3/blob/main/preprocessing/pre_processing_IWGC.py) · SLURM wrapper: [`preprocessing/pre_processing_IWGC.sb`](https://github.com/danifilho/IWGC_annotation_v3/blob/main/preprocessing/pre_processing_IWGC.sb)

Run it **once, before the structural pipeline**, when the structural run uses `predictor: braker4` with Illumina RNA-seq. The structural Snakefile starts at genome masking (EDTA) and expects the reads **already trimmed**. BRAKER4 then aligns them with HISAT2 itself.

BRAKER3 with Iso-Seq reads does not need this step.

## What it does

For each paired-end library, in parallel:

```
raw R1/R2 ──► FastQC ──► fastp ──► FastQC ──┐
                                            ├──► MultiQC (raw report, trimmed report) + trimming_summary.tsv
         (all libraries) ───────────────────┘
```

| Step | Tool (image) | What for |
|---|---|---|
| FastQC on raw pairs | FastQC 0.12.1 (`fastqc.sif`) | shows the adapter content and quality **before** trimming |
| fastp | fastp 1.4.0 (`fastp.sif`) | removes the adapter (`--adapter`, or auto-detection when empty), poly-G tails (`--trim_poly_g`, NovaSeq/NextSeq), and pairs shorter than 36 nt (`--length_required 36`) |
| FastQC on trimmed pairs | FastQC 0.12.1 | confirms the adapter is gone |
| MultiQC | MultiQC 1.35 (`multiqc.sif`) | one report for all raw libraries, one for all trimmed libraries (FastQC + fastp) |

FastQC runs before and after so the two MultiQC reports can be compared side by side: the "before" report is the reason trimming is needed, the "after" report is the proof it worked.

Only the pairs are trimmed: BRAKER4 takes paired reads only.

## Usage

```bash
python3 preprocessing/pre_processing_IWGC.py trim \
    --images /path/to/images \
    --reads-dir /path/to/illumina_data \
    --r1 '{lib}-pairsR1.fq.gz' --r2 '{lib}-pairsR2.fq.gz' \
    --adapter CTGTCTCTTATACACATCT \
    --out rnaseq --name AmaPa --jobs 5 --threads 16
```

| Option | Meaning | Default |
|---|---|---|
| `--images` | directory with `fastqc.sif`, `fastp.sif`, `multiqc.sif` | required |
| `--reads-dir` | directory with the raw pairs | required |
| `--r1`, `--r2` | file name of R1/R2; `{lib}` is the library name | `{lib}_R1.fastq.gz`, `{lib}_R2.fastq.gz` |
| `--libraries` | library names to process | every file matching `--r1` |
| `--adapter` | adapter sequence for both reads (Nextera `CTGTCTCTTATACACATCT`, TruSeq `AGATCGGAAGAGC`) | empty: fastp detects it from the read overlap |
| `--fastp-extra` | other fastp options | `--trim_poly_g --length_required 36` |
| `--out` | output directory | required |
| `--name` | prefix of the MultiQC reports | `rnaseq` |
| `--jobs` × `--threads` | libraries in parallel × fastp threads per library (fastp uses at most 16) | 4 × 16 |

Submit it as a SLURM job (`pre_processing_IWGC.sb`, 80 CPUs = 5 libraries × 16 threads). Do not run it on a development node.

Paths are resolved to their real location and those directories are bound into the containers, so symlinked paths such as `/mnt/research/...` work.

A finished library leaves `logs/<lib>.done`; rerunning the script skips it.

## Outputs (`--out`)

| Path | Content |
|---|---|
| `trimmed/<lib>_R1.fq.gz`, `_R2.fq.gz` | **trimmed pairs: the `rnaseq_dir` of the structural config** |
| `trimming_summary.tsv` | per library: raw and kept pairs, % kept, reads with adapter, Q30 and duplication after trimming, plus a total |
| `multiqc/<name>_raw.html`, `<name>_trimmed.html` | MultiQC reports |
| `fastp/<lib>.fastp.json/.html`, `fastqc_raw/`, `fastqc_trimmed/` | per-library reports |
| `logs/<lib>.log` | every command and its output |

Then, in `structural/config.yaml`:

```yaml
predictor: braker4
rnaseq_dir: /path/to/rnaseq/trimmed
rnaseq_r1: "{lib}_R1.fq.gz"
rnaseq_r2: "{lib}_R2.fq.gz"
```

The `_R1`/`_R2` names matter: BRAKER4 names each library after its R1 file without `_R1`.

## Result on *A. palmeri*

21 libraries (Nextera adapter), done in ~55 min with 5 × 16 CPUs:

- 968.3 M → 676.3 M pairs (69.8 % kept). The loss is almost all **adapter dimers** (pairs that are only adapter).
- Q30 after trimming ≈ 98.4 %.
- Libraries 03, 05, 10, 11, 17 and 20 are low-input (49–66 % duplication).

The script was checked against that first manual run: on library AZ7650001 it gives the same read and base counts, adapter-trimmed reads and filtering numbers (27,237,546 → 23,901,918 pairs; 5.5 min with 16 threads). Details in [Figuring out: *A. palmeri*](Figuring-Out-Amaranthus-BRAKER4).
