# Figuring out: *Alopecurus myosuroides* (blackgrass)

[← Figuring out](Figuring-Out)

Structural annotation of blackgrass (species code **AloMy**) with the v3 pipeline. There are two independent chromosome-level assemblies, from **BASF** and from **Bayer**. Each one is annotated **separately**, with the same evidence and the same settings.

**Status (2026-12-08)**
- Both annotations finished (B6): BASF 62,526 genes, BUSCO proteins C 95.5 %; BAYER 60,481 genes, C 97.5 % (poales_odb12).
- Final files in `$AL/{BASF,BAYER}/final_outputs/AloMy.v3.*`; delivered to `/mnt/research/Weed_lab/Alopecurus_myosuroides/AloMy_{BASF,BAYER}/AloMy_{BASF,BAYER}_v3/` (`structural/`, `busco/`, `helixer/`; `annotation_v3` is a link to `structural/` since the 2026-12-20 reorganization).

---

## Where everything is

`$AL` = `/mnt/gs21/scratch/dasilvaf/IWGC_annotation/Alopecurus_myosuroides/`. Everything runs in this folder. Weed_lab is input only.

| What | Path |
|---|---|
| Pipeline copy (`main` `444231e`) | `$AL/pipeline/` |
| RNA-seq trimming (shared) | `$AL/qc_trim/` (`trim_AloMy.sb`, `rnaseq/trimmed/`, `rnaseq/trimming_summary.tsv`, `rnaseq/multiqc/`) |
| Shared evidence and set-up scripts | `$AL/shared/` (`AloMy.flnc.bam`, `Lolium_rigidum_protein.fa`, `busco_downloads/lineages/poales_odb12`, `setup_AloMy.sb`, `make_configs.py`, `inputs.md5`, `source.md5`) |
| BASF annotation | `$AL/BASF/` (structural workdir: `config.yaml`, `inputs/`, `images/`, outputs) |
| BAYER annotation | `$AL/BAYER/` |

**Inputs in Weed_lab** (prepared by the lab):

| | BASF | BAYER |
|---|---|---|
| Genome | `Alopecurus_myosuroides/AloMy_BASF/AloMy_BASF_v1.0.fasta` | `Alopecurus_myosuroides/AloMy_BAYER/Alopecurus_myosuroides_BAYER.fasta` |
| Sequences | `Chr01`–`Chr07` + `Chr00` (192 scaffolds < 300 kb joined with 2,000 N; see `AloMy_BASF/README.txt`) | `Chr1`–`Chr7` + `Chr0` |
| Size / case | 3.6 Gb, upper case | 3.6 Gb, upper case |
| EDTA | `AloMy_BASF/EDTA_out/*.mod.EDTA.TEanno.gff3`: **82.18 % TE** | `AloMy_BAYER/EDTA_out/*.mod.EDTA.TEanno.gff3`: **82.38 % TE** |
| Previous annotation (not used as evidence) | `AloMy_Chr.v2.gff` | `AloMy_v01.0.gff` |

Shared evidence, in `Weed_lab/IWGC2_Reannottion_data/AloMy/`:
- RNA-seq: 21 libraries `AZ7400001`–`AZ7400021` (`-pairsR1/R2.fq.gz` + `-singles.fq.gz`, 100 bp).
- Iso-Seq: `Alomy_IsoSeq_Anther_Flower_Leaf_Pollen_Root.bam` (5.2 GB). Its header shows ccs 5.0.0 (`--min-rq 0.99`), lima 2.0.0 (5-plex barcodes) and isoseq refine 3.4.0 for each tissue (anther, flower, leaf, pollen, root), merged with `samtools cat`. So it is already **FLNC**: no lima/refine needed, unlike AmaPa.

---

## B1: RNA-seq trimming

**Adapter check.** First 100,000 R1 reads of 3 libraries:

| Library | Nextera `CTGTCTCTTATACACATCT` | TruSeq `AGATCGGAAGAGC` | poly-G (20 G) |
|---|---|---|---|
| AZ7400001 | 1,743 | 0 | 242 |
| AZ7400008 | 47,863 | 0 | 39,293 |
| AZ7400021 | 23,456 | 0 | 9,637 |

Nextera, as for AmaPa (same sequencing facility, `AZ` library names), with much poly-G in some libraries.

**How.** `$AL/qc_trim/trim_AloMy.sb` (job `22188653`, 80 CPUs):
```bash
python3 $AL/pipeline/preprocessing/pre_processing_IWGC.py trim --images $AL/images --name AloMy \
    --reads-dir /mnt/ufs18/rs-028/Weed_lab/IWGC2_Reannottion_data/AloMy \
    --r1 "{lib}-pairsR1.fq.gz" --r2 "{lib}-pairsR2.fq.gz" \
    --adapter CTGTCTCTTATACACATCT --out rnaseq --jobs 5 --threads 16
```

**Result.** **30.3 min**. 807,397,839 → **661,025,356 pairs (81.9 %)**; Q30 98.3–98.4 % in every library.

| Library | Pairs raw | Kept | With adapter |
|---|---|---|---|
| AZ7400008 | 116,848,733 | **48.2 %** | 54.3 % |
| AZ7400013 | 53,671,022 | 57.0 % | 53.3 % |
| AZ7400009 | 52,536,860 | 68.0 % | 41.0 % |
| AZ7400004 | 39,914,837 | 76.3 % | 30.3 % |
| other 17 libraries | 20.4–44.0 M | 79.4–98.9 % | 5.6–30.2 % |

Full table: `$AL/qc_trim/rnaseq/trimming_summary.tsv`. As for AmaPa, the libraries with many adapter reads lose the most pairs (short inserts, adapter dimers).

---

## B2: Set-up of the BASF and BAYER workdirs

**How.** `$AL/shared/setup_AloMy.sb` (job `22188669`):
- copies each genome and its EDTA `TEanno.gff3` from Weed_lab into `<assembly>/inputs/`, and the Iso-Seq BAM and *Lolium rigidum* proteins into `shared/` (md5 of the copies = md5 of the sources: `shared/inputs.md5`, `shared/source.md5`);
- hard-links the shared evidence and the images (`braker3`, `busco_v6.1.0`, `gffread`, `samtools`, `bedtools`, `helixer`) into each workdir;
- downloads BUSCO `poales_odb12` (BUSCO 6.1.0 image).

`$AL/shared/make_configs.py` writes each `config.yaml` from the pipeline template:

| Key | Value | Why |
|---|---|---|
| `species_abbreviation` | `AloMy` (both) | gene IDs differ by sequence name: `AloMyChr01g…` (BASF), `AloMyChr1g…` (BAYER) |
| `predictor` | `braker4` | dual mode: Illumina + Iso-Seq + proteins, as AmaPa Run 2 |
| `te_annotation_gff` | the lab's EDTA `TEanno.gff3` | only bedtools soft-masking runs; the EDTA `MAKER.masked` is hard-masked and is not used |
| `isoseq_reads` | `AloMy.flnc.bam` | |
| `rnaseq_dir` | `$AL/qc_trim/rnaseq/trimmed` (21 libraries) | |
| `protein_files` | *Lolium rigidum* (APGP CSIRO) + OrthoDB v12 Viridiplantae | close grass relative + broad set, as for *P. minor* |
| `braker4_jobs` | 1 | BASF and BAYER run at the same time: 2 × 48 threads |
| `braker4_config` | `mem_of_node: 360000` | 3.6 Gb genome (AmaPa, 384 Mb, used 180000) |
| `helixer` / `add_utrs` | `true` / `true` | Helixer genes at loci BRAKER missed, UTRs labelled by source (as the final AmaPa v3) |
| `helixer_mem_mb` | 180000 | chromosomes of ~500 Mb |
| `busco_lineage` | `poales_odb12` | grass |

**Home over quota.** The first dry-run failed: `OSError: [Errno 122] Disk quota exceeded: '/mnt/home/dasilvaf/.cache/snakemake/...'`. Snakemake writes its source cache to `~/.cache`. In both `run_structural_braker4.sb` copies: `export XDG_CACHE_HOME=$WD/tmp/cache`.

**Dry-runs.** 13 jobs each: `protein_db`, `isoseq_fasta`, `softmask`, `faidx_masked`, `braker`, `helixer`, `braker_hints`, `helixer_merge`, `finalize_gff3`, `add_utrs`, `extract_sequences`, `busco`, `all` (no `edta`).

```bash
cd $AL/BASF  && sbatch --job-name=AloMy_BASF  run_structural_braker4.sb   # 22190030
cd $AL/BAYER && sbatch --job-name=AloMy_BAYER run_structural_braker4.sb   # 22190031
```
- First submission (`22189899`/`22189900`) clashed with an identical submission from another session (`22189906`/`22189907`); both sides cancelled their own jobs at the same time, so all four were cancelled before starting. Resubmitted once per folder. Two orchestrators in one workdir must be avoided: `run_structural_braker4.sb` runs `snakemake --unlock` first.

## B3: First runs failed: scratch file-count limit

Both orchestrators failed after ~14 h (`22190030` BASF at 22:51, `22190031` BAYER at 21:47 on 12-02). BRAKER4's `run_genemark_es` failed in both (`22197251`, `22200021`, after 11.7 h and 9.9 h), and the Snakemake log of BAYER shows `[Errno 122] Disk quota exceeded`. The same error hit the AmaPa functional run.

**Cause.** The scratch space has a limit of **1,000,000 files** (and 50 TB; [ICER docs](https://docs.icer.msu.edu/Scratch_File_Systems)). `quota` does not show it. GeneMark-ES splits the 3.6 Gb genome into many pieces and writes one prediction file per piece: at the failure the BASF `GeneMark-ES/` had **299,497 files (25 GB)**, BAYER 105,975. With the other projects, scratch had ~1.04 M files.

GeneMark-ES cannot be skipped: in dual mode BRAKER4 also runs ProtHint, which is seeded with the GeneMark-ES genes. Snakemake deleted `gmes.log` (a declared output of the failed job), so GeneMark's own message is lost.

**What survived.**

| | Result |
|---|---|
| Helixer BASF | finished, **512.8 min** on a GPU (`22190141`), `helixer_outputs/AloMy.helixer.gff3`, kept |
| Helixer BAYER | cancelled after 8.0 h when its orchestrator ended (`22190137`); reruns with BAYER |
| BRAKER4 HISAT2, minimap2, hints | done; BRAKER4 resumes from them |

**First fix.** The two `GeneMark-ES/` folders were removed (Alopecurus: 470k → 65k files) and BASF was resubmitted alone (`22247727`). Not enough: after 2 h 46 min its GeneMark-ES already had 76k files, scratch was at ~719k, and the expected peak (≥ 300k files for GeneMark-ES, plus other projects) reached ~990k. Cancelled; replaced by B4.

---

## B4: GeneMark-ES on the node-local disk

**What.** A copy of BRAKER4 for blackgrass, `$AL/BRAKER4` (same commit `6a5ee16`; `shared_data` is a symlink to the AmaPa clone, which is unchanged). One rule changed, `rules/genemark/run_genemark_es.smk`, patch in the repo: `structural/patches/braker4_genemark_es_local_tmp.patch` (+ README):
- GeneMark-ES runs in `mktemp -d /tmp/local/$SLURM_JOB_ID/gmes_AloMy_XXXXXX` (SLURM `TmpFS = /tmp/local`; compute nodes have `TmpDisk=150000` MB) and the job asks `--tmp=100G` (`slurm_extra`). The container sees the node `/tmp` (`mount tmp = yes`).
- Only `genemark.gtf` comes back; `gmes.log` is written in the output dir as before; the temporary dir is deleted on exit.
- Same `gmes_petap.pl` command and inputs: same predictions.
- On failure, GeneMark's `*.log` are saved to `GeneMark-ES/failed_run_logs/gmes_logs.tgz` (B3's failure left no message).

**Config changes** (both workdirs): `braker4_dir: $AL/BRAKER4`; `braker4_jobs: 2`. With 1, BRAKER4 ran one SLURM job at a time: in B3 only 1 of the 21 HISAT2 alignments was done when GeneMark-ES (11 h) failed. Each BRAKER4 job is its own SLURM job, so 2 lets GeneMark-ES and the alignments run together.

**Dry-run** (BRAKER4, BASF): 61 jobs left, incl. `hisat2_align` ×20, `run_genemark_es` (with `slurm_extra=--tmp=100G`), `run_prothint`, `run_genemark_etp_isoseq`.

```bash
cd $AL/BASF  && sbatch --job-name=AloMy_BASF  run_structural_braker4.sb   # 22256768
cd $AL/BAYER && sbatch --job-name=AloMy_BAYER run_structural_braker4.sb   # 22256769
```

## B5: GeneMark-ES result; BAYER temp-file clash

**GeneMark-ES on the node-local disk (B4) worked:**

| | Node | Local files | Size | Genes |
|---|---|---|---|---|
| BASF | amr-246 | 331,687 | 25 GB | 128,937 |
| BAYER | amr-220 | 314,592 | 27 GB | 127,347 |

Alopecurus stayed at ~65–67k files in scratch (without the patch the two runs would have added ~650k).

**BAYER: HISAT2 failed.** `hisat2_align` AZ7400015 (`22257286`): `hisat2-align exited with value 141` (SIGPIPE) because `samtools sort` died: `failed to create temporary file ".../Amaranthus/tmp/AloMy_AZ7400015.0000.bam": File exists`. BRAKER4 names the sort temp files `{resources.tmpdir}/{sample}_{library}`, and `tmpdir` comes from the shared SLURM profile (`Amaranthus/tmp`). BASF and BAYER have the same sample name (`AloMy`) and the same 21 libraries, so their sorts of AZ7400015 ran at the same time on the same file names. BAYER's BRAKER4 then stopped (1 of 75 steps); its Helixer (GPU) keeps running, so its orchestrator stays alive.

BASF is fine: `samtools quickcheck` passes for its 21 BAMs, and AZ7400015 has 1.21 records per trimmed read, inside the range of the other libraries (1.15–2.24). No temp files were left.

**Fix (BAYER only; BASF alone then uses `Amaranthus/tmp`).** The five BRAKER4 rules that use `{resources.tmpdir}/{sample}_…` (`hisat2_align`, `run_stringtie` of `add_utr`, `sort_isoseq_sam`, `check_isoseq_bam`, `check_bam_sorted`) get `tmpdir = $AL/BAYER/tmp/braker4`:
```yaml
braker4_extra_args: "--set-resources hisat2_align:mem_mb=32000 \"hisat2_align:tmpdir='/mnt/.../BAYER/tmp/braker4'\" \"run_stringtie:tmpdir='…'\" …"
```
The inner quotes matter: Snakemake evaluates the value as Python, so a bare path fails (tested with BRAKER4's Snakemake and the same profile layout). `{params.extra}` goes through the shell, hence the double quotes around each item.

The BAYER GeneMark-ES result is kept, so its BRAKER4 resumes at the 20 remaining alignments.

---

## B6: Results of both annotations

BASF `22256768` finished 2026-12-04 17:54 (28.2 h); BAYER `22284721` finished 2026-12-05 03:46 (27.0 h). No more failures after B5. Scratch back to ~586k files.

| | BASF | BAYER |
|---|---|---|
| BRAKER4 genes / transcripts | 56,326 / 64,345 | 54,599 / 62,780 |
| Helixer genes added | 6,200 | 5,882 |
| **Final genes / mRNAs** | **62,526 / 70,545** | **60,481 / 68,662** |
| Single-exon transcripts | 36.6 % | 37.5 % |
| Mean CDS exons per transcript | 3.92 | 3.91 |
| mRNAs with both UTRs | 60.6 % | 58.7 % |
| 5' UTR from BRAKER4 / Helixer | 25,203 / 17,768 | 23,593 / 16,984 |
| Median protein length (aa) | 303 | 304 |
| Internal stops / not starting with M / CDS not ×3 | 0 / 13 / 6 | 0 / 21 / 3 |
| Genes on unanchored sequence (Chr00 / Chr0) | 344 | 3,128 |
| AUGUSTUS after optimization (gene Sn / Sp) | 44.7 / 24.2 % | 44.0 / 30.2 % |
| **BUSCO proteins, final (poales_odb12, n = 6,282)** | **C 95.5 % [S 79.4, D 16.1], F 0.9, M 3.6** | **C 97.5 % [S 86.9, D 10.6], F 1.0, M 1.5** |
| BUSCO genome (same lineage) | C 96.8 % [S 81.1, D 15.6], M 3.1 | C 98.7 % [S 88.8, D 9.9], M 1.1 |

- Both annotations are within ~1.3 points of their own genome BUSCO, so almost all of the gene space the assemblies contain was annotated.
- The BASF/BAYER differences (duplicated, missing) are already in the genome BUSCO, so they come from the assemblies, not from the annotation.
- Chromosome names differ (`Chr01…Chr07`, `Chr00` in BASF; `Chr1…Chr7`, `Chr0` in BAYER). BAYER has more genes on the unanchored sequence.

Outputs per assembly: `final_outputs/AloMy.v3.{gff3,proteins.fa,longest.proteins.fa,cds.fa,stats.txt,utr_summary.tsv}`, `busco_outputs/`, `braker_outputs/quality_control/`, `helixer_outputs/AloMy.helixer_added.tsv`.

---

## B7: Functional annotation of both assemblies

**Why.** The structural v3 annotations are delivered; the functional part (TSV + IWGC functional GFF3) is next.

**How.** One workdir per assembly, made with the portable `setup.sh` (functional module only), from a fresh clone of `main` (`0abc812`) in `$AL/iwgc_repo/`:
```bash
bash iwgc_repo/setup.sh --project $AL/functional_<ASM> --species AloMy_<ASM> --modules functional \
   --genome $AL/<ASM>/inputs/<genome>.fasta --databases-from <AmaPa functional>/databases \
   --images-from $AL/functional_images --executor local --cores 48 --yes
```
- `functional_images/` links the images of the AmaPa functional run (same tools and versions).
- Inputs (hard links): `<ASM>/final_outputs/AloMy.v3.gff3` → `functional/inputs/AloMy_<ASM>.v3.gff3`, and the genome.
- Settings: `interproscan_threads: 64`, `mmseqs_threads: 26`, `hmmer_threads: 8`, `multiloc_jobs: 40`, `CORES=80` (one 80-CPU node each, 250 GB).
- `ncbi_geneid_previous_gffs`: both earlier releases (`AloMy_Chr.v2.gff`: 21,945 genes with a GeneID; `AloMy_v01.0.gff`: 20,622).
- The run found two `setup.sh` bugs with `--modules functional`: `--genome` was not placed in `functional/inputs/` (`fasta_file` empty), and the dry run also tried the structural module. Fixed and tested (`main`, after `0abc812`).

| | BASF | BAYER |
|---|---|---|
| Workdir | `$AL/functional_BASF/functional/` | `$AL/functional_BAYER/functional/` |
| Job | `23339419` | `23339422` |
| Status | done 2026-12-21 (36 h 34 min) | done 2026-12-21 (35 h 41 min) |

**Results** (GFF3 gene lines; UniRef50 and Pfam from the TSV):

| | BASF | BAYER |
|---|---|---|
| Genes / proteins annotated | 62,526 / 62,508 | 60,481 / 60,451 |
| NCBI hit | 56,708 (90.7 %) | 55,315 (91.5 %) |
| ... with a GeneID | 54,837 | 53,576 |
| UniRef50 hit | 57,209 | 55,648 |
| Pfam domain | 52,819 | 51,667 |
| GO terms | 35,146 | 34,427 |
| `Unknown Protein` | 5,818 | 5,166 |

Checks: 19 of 19 steps, every InterProScan block has a result, columns 1-8 of the functional GFF3 identical to the delivered structural GFF3.

Delivered 2026-12-22 to `Weed_lab/Alopecurus_myosuroides/AloMy_<ASM>/AloMy_<ASM>_v3/functional/` (GFF3, TSVs, `tool_outputs/`, `run_config/`, README, md5sums).

---

## Open items

| Item | Status |
|---|---|
| BASF annotation run | done (B6) |
| BAYER annotation run | done (B6) |
| Delivery to Weed_lab (README, md5sums, group permissions) | done (2026-12-08) |
| Functional annotation (B7) | done and delivered (2026-12-22) |
| Two assemblies with the same species code share temp names | fixed for BAYER by `tmpdir`; a different `species_abbreviation` per assembly would avoid it |
| Other BRAKER4 steps with many files (GeneMark-ETP, ProtHint) | GeneMark-ETP reached ~93k files per run, then cleaned up; no fix needed |
| Ask ICER for a higher scratch file limit ("initial limit" 1M) | to consider |
| Species code / release names for the two assemblies | files delivered as `AloMy_BASF.v3.*` and `AloMy_BAYER.v3.*`; gene IDs keep `AloMy` |
| Free space in `/mnt/home` (over quota) | to do |

---

## Log

**2026-12-02**
- Inputs found in Weed_lab: both assemblies + EDTA (82 % TE), 21 RNA-seq libraries, Iso-Seq already FLNC.
- B1: trimming, 30 min, 81.9 % of pairs kept.
- B2: workdirs, configs, dry-runs; home quota worked around; BASF and BAYER submitted (`22190030`, `22190031`) after a double submission was cancelled.

**2026-12-03**
- B3: both runs failed in GeneMark-ES (scratch 1 M file limit). GeneMark-ES folders removed; Helixer BASF kept.
- B4: GeneMark-ES moved to the node-local disk (BRAKER4 copy + patch); `braker4_jobs: 2`; BASF `22256768` and BAYER `22256769` submitted together.
- B5: GeneMark-ES on local disk worked (both). BAYER HISAT2 failed on a temp-file clash with BASF; BAYER `tmpdir` separated.

**2026-12-04**
- BAYER resubmitted (`22284721`) with its own `tmpdir`; the 20 alignments ran without errors.
- BASF finished at 17:54 (B6).

**2026-12-05**
- BAYER finished at 03:46 (B6). Results of both runs recorded.

**2026-12-08**
- Delivered both annotations to `/mnt/research/Weed_lab/Alopecurus_myosuroides/AloMy_{BASF,BAYER}/annotation_v3/` (copies identical to scratch; genomes there identical to the annotated ones).

**2026-12-20**
- Weed_lab folders standardized: in each assembly folder `genome/` (assembly, soft-masked, EDTA), `AloMy_<asm>_v3/` (`structural/`, `busco/`, `helixer/`, README, md5sums) and the previous annotation in `AloMy_BASF_v2/` / `AloMy_BAYER_v1/`. Old file names are links. BASF `EDTA_out/` and `scaffold_rename/` are not group-writable: they stay and are linked from `genome/`.
- B7: functional annotation of BASF (`23339419`) and BAYER (`23339422`) submitted, 80 CPUs each.

**2026-12-22**
- B7 finished for both assemblies; checked and delivered to Weed_lab.
