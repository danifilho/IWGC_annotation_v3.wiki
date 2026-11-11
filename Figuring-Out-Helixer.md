# Figuring out: Helixer

[← Figuring out](Figuring-Out)

[Helixer](https://github.com/weberlab-hhu/Helixer) predicts genes *ab initio* with a deep-learning model: it uses no RNA-seq or protein evidence. This page tests it on *Amaranthus palmeri* (AmaPa), next to the BRAKER4 annotation of [Figuring out: *A. palmeri* with BRAKER4](Figuring-Out-Amaranthus-BRAKER4). Three questions:
1. Can Helixer run without a GPU?
2. What does it need to be configured?
3. How should its models be integrated with BRAKER's?

**Status (2026-11-11)**
- **1. CPU:** yes, with no changes. Same image and model; identical predictions; ~2.3× slower than a V100S ([H2](#h2-helixer-on-cpu-only)).
- **2. Configuration:** container + `land_plant` model + unmasked genome ([H1](#h1-helixer-on-gpu-amapa-genome)).
- **3. Integration:** TSEBRA with BRAKER's own hints, keeping every BRAKER model and adding only supported Helixer genes at new loci ([H3](#h3-integration-with-braker4-run-2)). Gain: +1 to +2 BUSCOs.
- **Pipeline:** optional branch `helixer: true` in the structural Snakefile ([H4](#h4-optional-helixer-branch-in-the-snakefile)). End-to-end test passed on AmaPa; on `main` since `444231e` (2026-11-11), documented in [Structural pipeline](Structural-Pipeline#4b-optional-helixer-genes-helixer--braker_hints--helixer_merge) and [Configuration](Configuration).
- **UTRs:** optional `add_utrs: true` adds BRAKER's evidence-based UTRs, then Helixer UTRs where BRAKER has none and the CDS is identical; column 2 of each line gives its source ([H5](#h5-utrs-from-braker-and-helixer-labelled-by-source)). AmaPa: 74 % of mRNAs with UTRs.

---

## Results at a glance

| | |
|---|---|
| Helixer 0.3.7, `land_plant_v0.3_a_0080`, whole AmaPa genome (384 Mb) on 1 V100S | **64.5 min**, 10.8 GB RAM, 24,796 genes |
| Same, Chr17A (15.1 Mb) on CPU only | **5.9 min**, ~8 cores, 20 GB RAM; models identical to the GPU run |
| BUSCO C (`embryophyta_odb12`): Helixer alone / BRAKER4 Run 2 | 95.8 % / 98.7 % |
| Run 2 + Helixer genes added by AGAT complement / TSEBRA (all introns) / TSEBRA (≥ 50 % introns) | 98.9 % (+2,998 genes) / 98.7 % (+392) / 98.8 % (+671) |
| UTRs: Helixer / BRAKER4 Run 2 / final GFF3 with BRAKER + Helixer UTRs (mRNAs with both UTRs) | 100 % / 63.7 % / 73.8 % |

## Contents

| Test | Result | Decision |
|---|---|---|
| [H1](#h1-helixer-on-gpu-amapa-genome) Helixer on GPU, AmaPa genome | Finished in 64.5 min. The `.err` "errors" are TensorFlow start-up messages. | Use these models for H3. |
| [H2](#h2-helixer-on-cpu-only) Helixer on CPU only | Chr17A in 5.9 min; identical gene models. | CPU is a valid fallback. |
| [H3](#h3-integration-with-braker4-run-2) Integration with BRAKER4 Run 2 | AGAT complement adds 2,998 genes, 36 % TE-like; TSEBRA adds 392–671 supported genes. | TSEBRA, new loci only. |
| [H4](#h4-optional-helixer-branch-in-the-snakefile) Optional branch in the Snakefile | `helixer: true` adds 3 rules. End-to-end on AmaPa: 25,364 genes (671 Helixer), BUSCO 98.8 %. | On `main` (`444231e`). |
| [H5](#h5-utrs-from-braker-and-helixer-labelled-by-source) UTRs from BRAKER and Helixer | Helixer UTRs on 100 % of transcripts; near BRAKER's where both exist (median ~60 bp). `add_utrs`: 73.8 % of mRNAs with both UTRs, source in column 2. | BRAKER first, Helixer only on identical CDS. |

Also: [Where everything is](#where-everything-is) · [Open items](#open-items) · [Log](#log)

---

## Where everything is

`$A` = `/mnt/gs21/scratch/dasilvaf/IWGC_annotation/Amaranthus/`

| What | Path |
|---|---|
| Lab Helixer project (H1) | `Weed_lab/projects/Run_Helixer/`: `02_scripts/run_helixer.sb`, `03_outputs/AmaPa_helixer.gff3`, `logs/AmaPa_helixer_20277628.*`, `images/helixer-docker_latest.sif`, `images/agat_1.4.0.sif` |
| Helixer models | `Weed_lab/software/databases/Helixer/land_plant/land_plant_v0.3_a_0080.h5` |
| CPU test (H2) | `$A/helixer/cpu_test/`: `helixer_cpu_Chr17A.sb`, `Chr17A_cpu.gff3`, `Chr17A_gpu.gff3` (Chr17A of H1); logs in `$A/helixer/helixer_cpu_Chr17A_*` |
| Integration analyses (H3) | `$A/helixer/integration/`: `overlap.py`, `support.py`, `helixer_vs_run2.tsv`, `helixer_support.tsv`, BUSCO runs; `tsebra/`: `helixer2gtf.py`, `classify.py`, TSEBRA outputs and BUSCO runs |
| Snakefile branch test (H4) | `$A/v3_structural_helixer_test/` |

---

## H1: Helixer on GPU, AmaPa genome

**Why.** First Helixer annotation of AmaPa, run with the lab script. The job looked like it had failed.

**How.** `Run_Helixer/02_scripts/run_helixer.sb` (SLURM `20277628`, 1 GPU, 8 CPUs, 64 GB):
```bash
singularity exec --nv --bind "${BASE}:${BASE}" --bind "${MODEL_DIR}:${MODEL_DIR}" "$SIF" Helixer.py \
    --fasta-path Weed_lab/Amaranthus/Amaranthus_palmeri.reference.genome.fasta \
    --lineage land_plant --species Amaranthus_palmeri \
    --downloaded-model-path Weed_lab/software/databases/Helixer \
    --gff-output-path Run_Helixer/03_outputs/AmaPa_helixer.gff3
```
- Image: `helixer-docker_latest.sif` = `gglyptodon/helixer-docker:helixer_v0.3.7_cuda_12.2.2-cudnn8_1` (Helixer 0.3.7, TensorFlow 2.15.1).
- Model: `land_plant_v0.3_a_0080.h5`, the README's best land-plant model. Default `--subsequence-length` 64152 with overlap.
- Helixer reads the plain genome FASTA: no masking, no evidence.

**Result.** `COMPLETED`, exit 0: 2026-11-02 16:26 → 17:30 (**64.5 min**) on a Tesla V100S-32GB, 10.8 GB RAM. The `.out` ends with "Helixer successfully finished the annotation".

| `AmaPa_helixer.gff3` | |
|---|---|
| genes / mRNAs | 24,796 / 24,796 (one transcript per gene) |
| CDS / exons | 140,026 / 151,051 |
| 5′ / 3′ UTR features | 31,636 / 28,609 |
| sequences | all 18 (Chr01A–Chr17A, Chr00A) |

**Why it looked like a failure.** The `.err` has many `E` / `W` lines, e.g. "Unable to register cuDNN factory", "Could not find TensorRT", the TensorFlow Addons end-of-life warning. These are TensorFlow start-up messages. The next lines show the GPU found and cuDNN loaded. The September LolRi and Lj Helixer runs have the same lines.

---

## H2: Helixer on CPU only

**Why.** Helixer is designed for a GPU. Can it run where no GPU is available (other clusters, the `braker3` local mode)?

**What the documentation says.** Helixer README: for realistically sized datasets, an Nvidia GPU (or Apple MPS) "will be necessary for acceptable performance". It does not give CPU times.

**How.** Same container and model, no `--nv`, no GPU requested. Chr17A (15.1 Mb, 4 % of the genome) extracted with `samtools faidx`. `$A/helixer/cpu_test/helixer_cpu_Chr17A.sb`, 32 CPUs, 64 GB:
```bash
singularity exec -B /mnt images/helixer-docker_latest.sif Helixer.py \
    --fasta-path Chr17A.fa --lineage land_plant --species Amaranthus_palmeri \
    --downloaded-model-path /mnt/ufs18/rs-028/Weed_lab/software/databases/Helixer \
    --gff-output-path Chr17A_cpu.gff3
```
- First attempt (`20458958`) failed in 15 s: with `--model-filepath`, Helixer requires `--subsequence-length` too. Fixed by using `--downloaded-model-path` + `--lineage`, as in H1.
- Second attempt: SLURM `20512669`, AMD EPYC 7H12 node.

**Result.**

| | |
|---|---|
| Runtime | **5.9 min** (wall 6:05) |
| CPU use | 803 % (≈ 8 cores of the 32 requested) |
| Peak RAM | 20 GB |
| Genes | 1,105 |
| Compared with Chr17A of the GPU run (`compare_models.py`) | **1,105 / 1,105 genes with identical CDS** |

- Whole-genome estimate: 384 Mb / 15.1 Mb × 5.9 min ≈ **2.5 h on CPU**, against 64.5 min on the V100S.
- `singularity exec --nv` on a node without a GPU gives no error; TensorFlow lists only `CPU:0` and runs on it. So the same command works on both, and the GPU is used when the node has one.
- RAM may grow with the longest sequence: check before running a genome with very large chromosomes on CPU.

---

## H3: Integration with BRAKER4 Run 2

**Why.** Helixer could add genes where BRAKER has none, e.g. some of the 9 gap BUSCOs ([test 10](Figuring-Out-Amaranthus-BRAKER4#test-10-busco-gap-how-far-is-99-)). How many genes, and how good are they?

**The lab method.** `Run_Helixer/02_scripts/integrate_results.sb` runs AGAT `agat_convert_sp_gxf2gxf.pl` then `agat_sp_complement_annotations.pl --ref <reference> --add <helixer>`. This adds every Helixer gene that does not overlap a reference gene. It does not add UTRs to the reference genes, although the script comment says "Integrating Helixer UTRs".

### Overlap and evidence support

`overlap.py` classifies each Helixer gene against `AmaPa.v3.gff3` of Run 2 (24,693 genes):

| Helixer genes | |
|---|---|
| all | 24,796 |
| CDS overlaps a Run 2 CDS, same strand | 21,526 |
| gene span overlaps a Run 2 gene, either strand | 21,798 |
| **no overlap: what AGAT complement would add** | **2,998** (1,317 single-exon, 1,058 with CDS < 300 bp) |
| Run 2 genes with no Helixer gene | 3,512 |

`support.py`: CDS introns matched exactly by an intron hint of Run 2 (`hintsfile.gff`: RNA-seq + Iso-Seq `src=E`, ProtHint), and the soft-masked (EDTA) fraction of the CDS.

| Helixer genes | Multi-exon: all introns supported | Multi-exon: no intron supported | CDS ≥ 50 % soft-masked |
|---|---|---|---|
| overlapping Run 2 (21,798) | 64.5 % | 4.6 % | 1.4 % |
| **not overlapping (2,998)** | **17.7 %** | **55.1 %** | **35.9 %** |

The genes AGAT would add are mostly unsupported, and a third look like transposable elements.

### Integration with TSEBRA

TSEBRA is the transcript selector BRAKER itself uses. It scores each transcript with the hints, and `--keep_gtf` forces a gene set into the output. So:
- every Run 2 transcript is kept (`--keep_gtf braker.gtf`);
- Helixer transcripts (`--gtf helixer.gtf`) are added only if the Run 2 hints support them;
- of those additions, only the ones at loci with no BRAKER CDS are used. TSEBRA also proposes Helixer alternatives at BRAKER loci (878 / 1,351 below): they are dropped, so BRAKER models never change.

**Conversion.** TSEBRA reads AUGUSTUS-style GTF. Helixer CDS include the stop codon (GFF3 convention), BRAKER GTFs do not. `helixer2gtf.py` writes the CDS without the last 3 bases and adds `stop_codon` (24,791 of 24,796 transcripts end with a stop codon), `start_codon` and `intron` lines.

**How.** BRAKER 3.1.1 container, `braker3.cfg` (BRAKER's TSEBRA settings: `intron_support 1.0`, E weight 20):
```bash
tsebra.py --keep_gtf braker_run2.gtf --gtf helixer.gtf --hintfiles hintsfile.gff \
    --cfg braker3.cfg --filter_single_exon_genes -o braker_plus_helixer.gtf
```
Second run with `intron_support 0.5`. Each takes about 1 min and 1.8 GB.

**Result.** BUSCO 6.1.0 `embryophyta_odb12` on the longest Run 2 protein per gene + the added Helixer proteins:

| Set | Helixer genes added | Added genes with CDS ≥ 50 % soft-masked | BUSCO C [S, D] | F | M |
|---|---|---|---|---|---|
| Run 2 alone | 0 | | 98.7 % [93.5, 5.1] | 0.3 % | 1.0 % |
| Helixer alone | | | 95.8 % [90.9, 4.9] | 2.7 % | 1.5 % |
| A. Run 2 + all non-overlapping Helixer genes (= AGAT complement) | 2,998 | 1,076 (36 %) | **98.9 %** [93.7, 5.2] | 0.3 % | 0.8 % |
| B. TSEBRA, `intron_support 1.0` | 392 | 126 (32 %) | 98.7 % [93.5, 5.2] | 0.3 % | 1.0 % |
| B without the soft-masked genes | 266 | 0 | 98.7 % [93.5, 5.1] | 0.3 % | 1.0 % |
| **C. TSEBRA, `intron_support 0.5`** | **671** | 170 (25 %) | **98.8 %** [93.6, 5.2] | 0.3 % | 0.9 % |

- Helixer alone: 64 BUSCOs are complete only in Run 2, 6 only in Helixer.
- The 4 gap BUSCOs that set A gains, and why B and C miss some:

| BUSCO | Helixer gene | CDS introns supported | CDS soft-masked | A | B | C |
|---|---|---|---|---|---|---|
| 1336069at3193 | `Chr07A_001450` | 5 / 12 | 1 % | ✔ | | |
| 1345216at3193 | `Chr03A_001448` | 8 / 11 | 1 % | ✔ | | ✔ |
| 1345393at3193 | `Chr13A_000165` | single-exon | 100 % | ✔ | | |
| 201289at3193 | `Chr02A_001500` | 4 / 4 | 100 % | ✔ | ✔ | ✔ |

- Two real genes have only partial hint support, and two lie inside EDTA-masked regions, one of them fully supported by RNA-seq. No simple filter gets all 4 without the unsupported and TE-like genes of set A.

**Conclusions.**
1. AGAT complement adds ~3,000 genes for +4 BUSCOs; most have no evidence and a third are TE-like.
2. TSEBRA with BRAKER's hints is the principled filter: +392 genes (all introns supported) or +671 (≥ 50 %), for +1 or +2 BUSCOs.
3. The gain is small because Run 2 is already at the genome BUSCO (98.8 %).
4. A quarter to a third of the added genes are mostly soft-masked; they have hint support, so they may be expressed TE genes. The functional annotation can flag them.

---

## H4: Optional Helixer branch in the Snakefile

**Why.** Make Helixer an optional part of the structural pipeline, off by default.

**Design.** `helixer: true` in `structural/config.yaml` (or `snakemake --config helixer=true`) adds three rules between `braker` and `finalize_gff3`:

| Rule | What it does |
|---|---|
| `helixer` | `Helixer.py` on the unmasked genome (`fasta_file`), always with `--nv`. With `helixer_gff` set, it only copies that GFF3 from `inputs/`. |
| `braker_hints` | copies BRAKER's `hintsfile.gff` (BRAKER3 `braker_outputs/`, BRAKER4 `output/<SP>/results/`, or `braker4_results`) |
| `helixer_merge` | `helixer2gtf.py` → TSEBRA (`braker3.cfg` with `intron_support: helixer_intron_support`) → `helixer_merge.py`: keeps Helixer transcripts at loci with no BRAKER CDS and appends them to `braker.gtf` |

- `finalize_gff3` then numbers BRAKER and Helixer genes together. Helixer genes keep `Helixer` in column 2 and their Helixer ID in `braker_id=`.
- Also written: `helixer_outputs/<SP>.helixer.gff3` and `<SP>.helixer_added.tsv` (one row per added gene).
- With `helixer: false` the workflow is unchanged: 6 jobs, against 9 with Helixer (dry-runs).

New config keys:
```yaml
helixer: false
helixer_gff: ""                # Helixer GFF3 already made, in inputs/: skips Helixer
helixer_image: images/helixer.sif
helixer_lineage: land_plant
helixer_model_dir: ""          # absolute; in extra_binds if outside volume_name
helixer_gpu: true              # ask SLURM for a GPU (helixer_partition, gres gpu:1)
helixer_partition: general-long-gpu
helixer_threads: 8
helixer_mem_mb: 64000
helixer_extra_args: ""
helixer_intron_support: 0.5
```

**GPU or CPU.** Helixer uses the GPU when the node has one and the CPU otherwise (H2). A SLURM job cannot detect that before submission, so `helixer_gpu` only decides whether the job asks for one. Both settings give the same models.

**Problems found while testing.**

| Problem | Fix |
|---|---|
| `--config helixer=false` still ran Helixer: the value arrives as the string `"false"` | the flags are read as text (`true`/`1`/`yes`) |
| SLURM executor plugin: "The --generic-resources-(GRES) option is not allowed in the 'slurm_extra' parameter" | GPU requested with the plugin's `gres: "gpu:1"` resource |
| CPU mode used the 16 GB default, but H2 needed 20 GB | `helixer_mem_mb` (64 GB) in both modes |
| Test workdir: `faidx_masked` failed, `images/samtools.sif` missing | test set-up error: image added |
| `finalize_gff3.py` folded a stop codon into the CDS only when it touched the last CDS segment. 28 added Helixer models lost it: 9 with the codon split by an intron (CDS 1–2 nt short, not a multiple of 3) and 19 with the codon alone on its last exon | a stop codon, or part of one, after an intron becomes its own CDS segment. BRAKER models unchanged, so the delivered Run 1 and Run 2 GFF3 are not affected |

**Test.** `$A/v3_structural_helixer_test/`: Run 2 BRAKER4 results reused (`braker4_results`), Run 2 soft-masked genome (`softmasked_genome`), `helixer: true`, `helixer_intron_support: 0.5`.
- Orchestrator `20512827`. The `helixer` rule was submitted to `general-long-gpu` with `gres/gpu:1` (`20512855`) and ran on `nvl-005` in **64 min**.
- `helixer_merge`: 1 min (`20520787`); 671 genes added, 1,325 Helixer alternatives at BRAKER loci dropped. The list of 671 genes is identical to H3 set C.
- After the stop-codon fix, `finalize_gff3`, `extract_sequences` and `busco` were rerun (`20710049`).

| Final `AmaPa.v3.gff3` | Run 2 | Run 2 + Helixer |
|---|---|---|
| Genes / mRNAs | 24,693 / 29,353 | **25,364 / 30,024** (24,693 `BRAKER4` + 671 `Helixer`) |
| BUSCO C [S, D], F, M | 98.7 % [93.5, 5.1], 0.3, 1.0 | **98.8 %** [93.6, 5.2], 0.3, 0.9 |
| Proteins with internal stop | 0 | 0 |
| Proteins not starting with M | 6 | 7 |
| CDS length not a multiple of 3 (`stats.txt`) | 3 | 3 |

- The `helixer_gpu: false` path was checked by dry-run only (no GPU partition or gres requested). The CPU run itself is H2.
- 8 BRAKER models have a CDS not divisible by 3 in the GFF3, in Run 2 too: 5 are partial at the 5′ end, 3 were not investigated.

## H5: UTRs from BRAKER and Helixer, labelled by source

**Why.** Two requests:
- flag the Helixer-predicted genes as "Helixer" rather than "BRAKER" in column 2;
- Helixer predicts 5′ and 3′ UTRs on every transcript (probably too often). Merge the UTRs into the gene models, but show which features come from Helixer and which from BRAKER.

**Column 2.** Already done in H4: genes added from Helixer have `Helixer` in column 2 (all their lines), BRAKER genes have `BRAKER4`. Column 2 is set per line in GFF3, so a gene can mix sources.

### How often each tool predicts UTRs

`$A/utr_compare/utr_stats.py` (BRAKER artefacts dropped, [test 9](Figuring-Out-Amaranthus-BRAKER4#test-9-utrs-from-braker4)):

| | Helixer (`AmaPa_helixer.gff3`) | BRAKER4 Run 2 (`braker_utr.gtf`) |
|---|---|---|
| mRNAs | 24,796 | 29,353 |
| with 5′ and 3′ UTR | **24,796 (100 %)** | 18,687 (63.7 %) |
| median 5′ / 3′ UTR length | 171 / 294 bp | 163 / 325 bp |

- Helixer puts both UTRs on every transcript: it is a model prediction, with no evidence.
- BRAKER4 adds a UTR only where a StringTie transcript (RNA-seq + Iso-Seq) supports it (`stringtie2utr`).

### Do Helixer UTRs agree with BRAKER's?

`$A/helixer/integration/utr_agree.py` pairs BRAKER and Helixer transcripts with an **identical CDS** and compares their UTRs. For the outer end (5′ start, 3′ end) it gives the distance in bp when both have a UTR.

```bash
python3 utr_agree.py AmaPa_helixer.gff3 $A/v3_structural_run2/braker4_run/output/AmaPa/results/braker_utr.gtf.gz
```

14,118 of 29,353 BRAKER transcripts have the same CDS as a Helixer transcript:

| | 5′ UTR | 3′ UTR |
|---|---|---|
| UTR in both | 11,344 | 11,350 |
| Helixer only | 2,774 | 2,768 |
| BRAKER only | 0 | 0 |
| Outer-end distance when both: median / ≤ 50 bp / ≤ 200 bp | 59 bp / 44.5 % / 86.0 % | 60 bp / 44.5 % / 80.3 % |

- Where there is transcript evidence, the Helixer UTR ends are close to BRAKER's, so they are not random.
- The "Helixer only" UTRs (~20 % of the pairs) have no transcript behind them: they may be right or not.

### `add_utrs` option

`add_utrs: true` in `config.yaml` (default `false`) adds rule `add_utrs` after `finalize_gff3`. `finalize_gff3` then writes `braker_outputs/<SP>.v3.cds_only.gff3`, and `scripts/add_utrs.py` writes `final_outputs/<SP>.v3.gff3`.

Per transcript and per side (5′, 3′):
1. **BRAKER's UTR** from `braker_utr.gtf` (BRAKER4 results; BRAKER3 only with `--addUTR=on`). Column 2 = the gene's label (`BRAKER4`).
2. Else, with `helixer: true`, **the UTR of the Helixer transcript with the identical CDS**. Column 2 = `Helixer`.
3. Genes added from Helixer keep their own Helixer UTRs.

- The CDS is never changed. A source is used only if its CDS + stop codon is identical to the GFF3 CDS (0 mismatches on AmaPa).
- `braker_utr.gtf` artefacts are removed:
  - UTR features identical to the stop codon are dropped;
  - BRAKER's 3′ UTR **starts on the stop codon** (e.g. `g135.t1`: stop 3,359,018–3,359,020, 3′ UTR 3,359,018–3,359,784). The GFF3 CDS includes the stop codon, so these 3 bp are clipped;
  - a side whose UTR still overlaps the CDS, or lies on the wrong side of it, is dropped.
- Exons = union of CDS and UTR segments, renumbered 5′ → 3′; mRNA and gene coordinates grow to include the UTRs. Exons keep the gene's label.
- UTR IDs as in the IWGC v1 files: `<mRNA>:five_prime_utr`, `<mRNA>:three_prime_utr`; line order exons, CDS, 5′ UTR, 3′ UTR.
- `final_outputs/<SP>.v3.utr_summary.tsv` counts UTRs by source; `stats.txt` gets "mRNAs with 5′ / 3′ / both UTRs" lines by source.
- Functional GFF3 (`iwgc_functional_gff.py`): column 2 becomes `gff_source` (`IWGC_v3`) except lines with `Helixer`, which keep `Helixer`. So the release GFF3 shows the Helixer genes and Helixer UTRs.

Example, a BRAKER gene whose 3′ UTR comes from Helixer:
```
Chr01A  BRAKER4  mRNA             ...
Chr01A  BRAKER4  exon             ...
Chr01A  BRAKER4  CDS              ...
Chr01A  BRAKER4  five_prime_UTR   ...   transcript evidence
Chr01A  Helixer  three_prime_UTR  ...   from the Helixer model with the same CDS
```

### Test on AmaPa

1. `add_utrs.py` alone on the H4 GFF3 (CDS only), with and without Helixer: 11 s.
2. Pipeline: `$A/v3_structural_helixer_test/` with `helixer: true`, `add_utrs: true` (orchestrator `20861978`: `finalize_gff3`, `add_utrs`, `extract_sequences`, `busco`). Final GFF3 identical to step 1.

Checks (`tmp/utr/check_gff.py`, gffread), all passed:
- CDS lines, gene and mRNA IDs identical to the CDS-only GFF3; proteins from gffread identical, sequence by sequence;
- no overlapping exons; exons = CDS + UTR exactly; no UTR overlaps the CDS or lies on the wrong side; mRNAs inside their genes and never shorter than before.

| `AmaPa.v3.gff3` (25,364 genes, 30,024 mRNAs) | BRAKER UTRs only | **BRAKER + Helixer UTRs** |
|---|---|---|
| mRNAs with 5′ UTR | 18,809 (62.6 %) | **22,267 (74.2 %)**: 18,809 BRAKER4 + 3,458 Helixer |
| mRNAs with 3′ UTR | 18,880 (62.9 %) | **22,332 (74.4 %)**: 18,880 BRAKER4 + 3,452 Helixer |
| mRNAs with both UTRs | 18,566 (61.8 %) | **22,152 (73.8 %)** |
| genes with a both-UTR mRNA | | 20,456 (80.6 %) |
| BUSCO C | 98.8 % | 98.8 % (proteins unchanged) |

- "BRAKER UTRs only" = `add_utrs.py` without the Helixer GFF3. Per BRAKER mRNA it is 18,566 / 29,353 = 63.3 % with both UTRs, against 63.7 % in test 9: the difference is the sides dropped for overlapping the CDS.
- Helixer UTR sides: 671 genes added from Helixer + 2,915 BRAKER mRNAs that received at least one Helixer UTR. 557 BRAKER mRNAs have their 5′ and 3′ UTRs from different sources.
- Line counts by column 2: `BRAKER4` five_prime_UTR 23,092 / three_prime_UTR 21,489; `Helixer` 4,285 / 3,936 (UTR lines, one per segment).

**Conclusions.**
1. Each UTR line says where it came from; BRAKER (evidence) wins over Helixer.
2. With Helixer, 74 % of mRNAs have UTRs (64 % with BRAKER alone; v1 MAKER 55 %).
3. CDS and proteins do not change, so BUSCO and the functional annotation are unaffected.

---

## Open items

| Item | Status |
|---|---|
| ~~Merge the branch into `main` and document it in [Structural pipeline](Structural-Pipeline) and [Configuration](Configuration)~~ | done (`444231e`) |
| Choose `helixer_intron_support` (1.0 conservative, 0.5 recovers 1 more BUSCO for +279 genes) | to decide |
| Flag soft-masked (TE-like) Helixer genes, e.g. with the functional annotation | proposed |
| Whole-genome CPU run, to confirm the ~2.5 h estimate and the RAM | proposed |
| ~~`add_utrs` (H5): merge into `main` with the Helixer branch~~ | done (`444231e`) |

---

## Log

**2026-11-02**
- Helixer on the AmaPa genome with the lab script (`20277628`, GPU): 64.5 min, 24,796 genes.

**2026-11-05**
- H1 checked: the job had finished; the `.err` lines are TensorFlow start-up messages.
- H3: overlap with Run 2, evidence support, BUSCO of Helixer and of Run 2 + non-overlapping Helixer genes; TSEBRA integration with `intron_support` 1.0 and 0.5.
- H2 first attempt failed (`--model-filepath` needs `--subsequence-length`).

**2026-11-06**
- H2: Chr17A on CPU in 5.9 min, models identical to the GPU run.
- H4: Helixer branch added to the Snakefile (`helixer: true`); end-to-end test submitted (`20512827`). Helixer rule on GPU in 64 min; 671 genes added, same as H3 set C.

**2026-11-09**
- H4: stop codons after an intron were lost in `finalize_gff3.py` for 28 Helixer models. Fixed; BRAKER models unchanged.
- Final steps rerun (`20710049`): 25,364 genes, BUSCO 98.8 %. End-to-end test passed.

**2026-11-11**
- Column 2 already marks Helixer genes (H4); the functional GFF3 now keeps `Helixer` too.
- Helixer branch and `add_utrs` committed to `main` (`444231e`); Structural pipeline, Configuration and Changelog pages updated.
- H5: Helixer UTRs on 100 % of transcripts; compared with BRAKER UTRs on 14,118 CDS-identical pairs. `add_utrs` option added and tested on AmaPa (`20861978`): 22,152 mRNAs (73.8 %) with both UTRs, proteins and BUSCO unchanged.
