# Figuring out: adding the lncRNA pipeline to the IWGC pipeline

[← Figuring out](Figuring-Out)

The lncRNAs of `ncrna_lncrna: true` come from FEELnc `codpot`, the weakest part of the [ncRNA genes](Figuring-Out-ncRNA) step. This page adds a dedicated lncRNA pipeline, [IWGC_lncRNA_pipeline](https://github.com/JohnLemas/IWGC_lncRNA_pipeline), to the IWGC annotation pipeline as an option. It assembles transcripts from RNA-seq and keeps those that a filter, three coding-potential models and a protein search all call non-coding.

**Status (2026-12-23)**
- **L1, original scripts on *A. thaliana*:** done. 557 lncRNA transcripts in 411 loci from 20 libraries; 75% overlap a lncRNA of the author's 375-library run on the same strand.
- **Integration (a rule set behind a flag such as `--lncrna`):** not started. L1 is the reference for the port.

## Contents

- [Plan](#plan)
- [What the pipeline runs](#what-the-pipeline-runs)
- [L1. Original scripts, *A. thaliana*, 20 libraries](#l1-original-scripts-a-thaliana-20-libraries)
- [L1 results](#l1-results)
- [Issues found in the original scripts](#issues-found-in-the-original-scripts)
- [Open questions](#open-questions)

---

## Plan

1. **L1.** Run the original SLURM scripts, unchanged, on a small public dataset.
2. **L2.** Port them to Snakemake rules and check that the port gives the same lncRNAs as L1.
3. **L3.** Turn the rules into an option of the structural pipeline and run it on *A. palmeri*. Compare with the 970 FEELnc `codpot` genes.

## What the pipeline runs

Version `61f2cce` (2026-12-15). It is based on Plant-LncRNA-pipeline-v2 (Tian et al.), with STAR, rRNA filtering, expression per tissue and a retrained LncFinder model.

| Phase | Steps |
|---|---|
| 1. Reads to alignment | fastp → SortMeRNA (default database + rRNAs that barrnap finds in the genome) → STAR (maximum intron length taken from the annotation) |
| 2. Transcripts | StringTie per library → merge → transcripts absent from the annotation (`MSTRG`) are the candidates → TPM matrix, tissue of each candidate (gffcompare) |
| 3. Prediction | FEELnc filter (≥ 200 nt, no overlap with coding exons; single-exon antisense transcripts only from stranded libraries) → CPAT, PlantLncBoost and no DIAMOND hit in Swiss-Prot → LncFinder with secondary structure |
| 4. Final set | transcripts that pass everything → position relative to genes (FEELnc classifier) → overlap with TEs (EDTA) → GTF, FASTA and tables, all isoforms and longest per locus |

Inputs: genome, mRNA GTF, EDTA GFF3, reads, and a metadata table with one line per library (run ID, name, tissue, condition, strandedness).

## L1. Original scripts, *A. thaliana*, 20 libraries

Folder: `/mnt/gs21/scratch/dasilvaf/iwgc_lncRNA_v2/`

**Reference to compare with.** The author's own *A. thaliana* run used all the libraries of the metadata table. Its results are in [lncRNA_MetDev](https://github.com/JohnLemas/lncRNA_MetDev) (`A.tha/03_outputs`): 908 lncRNA transcripts in 607 loci. With 20 libraries we expect fewer. The useful check is how many of ours are also in that set.

**Data.** 20 of the 375 runs in that metadata table, chosen to cover every tissue, stranded and unstranded, paired-end and single-end:

| Study | Tissue | Runs | Strandedness | Layout |
|---|---|---|---|---|
| PRJNA395944 | seedling | 4 | R-stranded | paired |
| PRJDB5141 | root | 4 | unstranded | paired |
| PRJEB19974 | rosette | 4 | unstranded | paired |
| PRJNA494179 | inflorescence, leaf, silique | 2 each | R-stranded | paired |
| PRJNA435737 | seedling | 2 | unstranded | single |

Only the first 20 million reads (or read pairs) of each run are used. The files come from the public AWS copy of SRA (`download_sra.sb`): resumable download, `vdb-validate`, then `fastq-dump --split-3`, with the number of reads and pairs checked. The first attempt streamed the FASTQ files from ENA, but the connections were cut and most files were incomplete after three tries.

**Reference files.** Genome and annotation: NCBI `GCF_000001735.4` (TAIR10.1), prepared with the author's `datasets_cleanup.sb`. TEs: EDTA 2.2.2 (`--species others --step all --anno 1 --sensitive 0`).

**How it runs.** The submit scripts have no job dependencies: each one has to be run again when the previous jobs end. `driver.sb` (1 CPU) does that until every step is done, and limits SortMeRNA to 5 tasks at a time (80 CPUs).

| Job | What | Result |
|---|---|---|
| 23476293 | 14 public images | OK |
| 23476381 | images built from the author's recipes | SortMeRNA, PlantLncBoost and R tools OK; CPAT and LncFinder failed (issues 2 and 6) |
| 23479165 | LncFinder image, second build | OK; the plant model calls 29 of 29 annotated lncRNAs non-coding and 27 of 28 mRNAs coding |
| 23476510 | reference preparation | OK; intron limit 5,000 bp from 133,494 junctions, same as the author's run |
| 23476709 | DIAMOND database, Swiss-Prot | OK |
| 23476382 | EDTA | OK |
| 23476380 | download from ENA | failed, replaced by 23479164 |
| 23479164 | download from SRA, 20 runs | OK, 20 of 20 |
| 23476511 | `driver.sb`, first submission | cancelled before starting, because a job it depended on failed |
| 23479166 | `driver.sb` | stopped in phase 1 by a bug in our driver: its loop guard counted each new batch of samples as a repetition. No pipeline step failed |
| 23522310 | `driver.sb`, resumed | phases 1 to 3 and step 16 OK; step 17 failed twice (issues 7 and 8) |
| 23534527 | step 17 with the two fixes | OK |

Changes to the scripts: the paths in `config.sh` and `datasets_cleanup.sb`, the paths of the R scripts in the image recipes, and the call to the R program in step 17 (issue 8).

## L1 results

| Step | Transcripts |
|---|---|
| StringTie candidates | 13,199 |
| pass the FEELnc filter | 1,130 |
| pass everything (final set) | 557, in 411 loci |

Position of the 557 relative to the nearest gene: 106 antisense exonic, 89 upstream, 77 downstream, 67 intergenic, 58 bidirectional, 4 intronic, 156 without category (28%; 26% in the author's run). 139 overlap a TE.

**Compared with the author's run** (overlap of exons on the same strand):

| | L1, 20 libraries | Author, 375 libraries |
|---|---|---|
| Transcripts | 557 | 908 |
| Loci | 411 | 607 |
| Single-exon transcripts | 81 | 99 |
| Overlap the other set | 420 (75%) | 512 (56%) |

- Of our 476 multi-exon transcripts, 300 have an intron chain identical to one in the author's set.
- 137 of ours have no match in the author's final set. 34 of them overlap transcripts that passed FEELnc there and were rejected later, 23 of the 34 with a Swiss-Prot hit. The other 103 do not overlap any FEELnc survivor of that run. The cause was not checked; a different assembly from 20 libraries is a likely one.

**Cost:** about 390 core-hours, 336 of them in SortMeRNA (16 CPUs per library, up to 4.5 h). All the other steps take less than 1 h each.

## Issues found in the original scripts

| # | Issue | Effect | What we did |
|---|---|---|---|
| 1 | The SortMeRNA database link in the README gives 404: the `v6.0.2` release has no `smr_v6.0.2_default_db` | No database | Same file name from release `v7.1.0` |
| 2 | `cpat_plant.def` (Ubuntu 18.04) does not build without root on the cluster: `apt` cannot call `setgroups` | No CPAT image | Public image `biocontainers/cpat:1.2.4--pyh24bf2e0_1`, same version. It loads the plant model and gives probabilities |
| 3 | Steps 11, 12 and 14 read `CANDIDATES_FASTA`; `config.sh` says they read `MODEL_FASTA` | In the default mode, CPAT, PlantLncBoost and DIAMOND run on all candidates instead of the FEELnc survivors. By the code, the final set is the same, only slower | Left as is in L1; to fix in the port |
| 4 | The README puts strandedness in column 4 of the metadata; the scripts read column 5 | A table made from the README stops phase 2 | Column 5 |
| 5 | Steps 02 and 03 load the cluster modules `CD-HIT` and `pigz` | Not portable | Left as is in L1; containers in the port |
| 6 | The test at the end of `lncfinder.def` stops the build: it retrains a model on random sequences and `make_frequencies` fails (`object 'freq.res' not found`) | No LncFinder image, although the installation is complete | Build with `--notest`, then test the prediction with the retrained plant model on 30 annotated lncRNAs and 30 mRNAs |
| 7 | `intersect_lncRNA_TE.R` reads the attribute `Classification` (EDTA 1.9.6). EDTA 2.2.2 writes `classification` | Step 17 stops | Renamed the attribute in the TE file. The IWGC pipeline uses EDTA 1.9.6, so its files work as they are |
| 8 | `17_finalize.sb` calls `build_final_annotation.R` with `--expr_out`, `--tpm_matrix`, `--tpm_summary` and `--min_stranded_samples`; the published R file has none of them | Step 17 stops. The published R file is older than the script | In our copy, call it with the options it has (`--tpm`) and build the expression table with `awk`. The strand-support information of the newer version is missing |
| 9 | In `intersect_lncRNA_TE.R`, `pintersect` takes the strand into account while the search ignores it | The `Overlap` column is 0 when the lncRNA and the TE are on opposite strands. Only in the intermediate file, not in the final tables | Left as is in L1; to fix in the port |

## Open questions

- **Strandedness of our Illumina libraries.** *A. palmeri* and blackgrass have no library metadata. Strandedness can be measured from the alignments (RSeQC `infer_experiment.py`); tissue cannot. If the libraries are unstranded, all single-exon candidates are dropped.
- **Relation to `ncrna_lncrna`.** Whether the new step replaces FEELnc `codpot` or both stay available.
- **Newer R file.** Whether there is a newer `build_final_annotation.R` (issue 8). The port should use it.
- **SortMeRNA.** It is 86% of the compute time. To decide whether it can be optional for poly-A libraries.
