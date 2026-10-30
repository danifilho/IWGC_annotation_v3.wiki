# Structural pipeline: step by step

Snakefile: [`structural/Snakefile`](https://github.com/danifilho/IWGC_annotation_v3/blob/main/structural/Snakefile) · config: [`structural/config.yaml`](https://github.com/danifilho/IWGC_annotation_v3/blob/main/structural/config.yaml)

```
genome.fasta ──► edta ──► softmask ───────────────────────┐   (te_annotation_gff skips edta; softmasked_genome skips both)
                                                          ▼
protein_files ──► protein_db ───────────────────────► braker ──► finalize_gff3 ──► extract_sequences ──► busco
isoseq_reads ──► isoseq_fasta ──► minimap2 ─────────────┘  ▲        (predictor: braker3)
trimmed RNA-seq (pre-processing) ───────────────────────┘           (predictor: braker4)
                                     augustus_config ──────┘
```

`predictor` chooses the gene predictor: **`braker3`** (proteins + Iso-Seq reads, one `braker.pl` run on one node) or **`braker4`** (proteins + trimmed Illumina RNA-seq, optionally + Iso-Seq reads = **dual mode**, the BRAKER4 Snakemake workflow on SLURM). The Illumina reads are trimmed beforehand by [Pre-processing](Pre-processing).

Each section below gives what the step does, the tool, its outputs, and **the result on *Phalaris minor*** (allotetraploid, 4.92 Gb, 15 sequences: Chr01C–Chr07C, Chr01B–Chr07B, Chr00).

---

## 1. Repeat masking: `edta` → `softmask`

**EDTA** replaces the RepeatModeler/RepeatMasker masking of the v2 pipeline. The command is the one used by the lab in `Weed_lab/projects/Run_EDTA` (John Lemas), with the inputs taken from the config:

```bash
EDTA.pl --genome inputs/<fasta_file> --species others --step all [--cds inputs/<edta_cds>] \
        --anno 1 --evaluate 0 --sensitive 0 --overwrite 1 --threads <edta_threads>
```

| Rule | Tool (image) | Output |
|---|---|---|
| `edta` | EDTA 1.9.6 (`EDTA.sif`) | `edta_outputs/<genome>.mod.EDTA.TEanno.gff3` (whole-genome TE annotation), `.TElib.fa` (TE library), `.TEanno.sum` (summary); log in `logs/edta.log` |
| `softmask` | `bedtools maskfasta -soft` (bedtools 2.31.1) | `masking_outputs/<genome>.softmask.fasta` (prints the % masked) |
| `faidx_masked` | `samtools faidx` | `.fai` of the masked genome (used for gene ordering) |

- **EDTA options.**
  - `--species others` is right for every species except rice and maize.
  - `--cds` is the CDS of the species or a close relative. It removes gene-derived sequences from the TE library, which lowers false positives.
  - `--anno 1` runs RepeatMasker with the EDTA library and writes the `TEanno.gff3` used for masking.
  - `--evaluate 0` skips a slow consistency check that does not change the annotation.
  - `--sensitive 1` would add RepeatModeler (3–5× slower).
- **Image.** `EDTA.sif` must contain GNU `grep`/`sed`/`gawk`. The plain `quay.io/biocontainers/edta:1.9.6` image ships busybox `grep`, which breaks EDTA. The lab image (`Run_EDTA/images/EDTA_1.9.6.sif`) adds the GNU tools.
- **Sequence names.** `softmask` stops with an error if the TE GFF names a sequence that is not in the genome. EDTA may shorten names longer than 15 characters in its `.mod` genome.
- **Shortcuts.**
  - `te_annotation_gff`: an EDTA `TEanno.gff3` already made for this genome. Only `softmask` runs.
  - `softmasked_genome`: an already soft-masked genome. No masking at all.
- **Soft-masking, never hard-masking.** BRAKER uses lowercase as "repeat" information, but still allows genes there. EDTA's `MAKER.masked` is hard-masked (N) and must not be used.

**Resources.** *A. palmeri* (384 Mb): 47.43 % TE, **15 h 54 min on 8 threads, 21 GB RAM**. Soft-masking with bedtools takes under a minute.

***P. minor*:** the v3 run reused an EDTA library + RepeatMasker soft-masked genome (`softmasked_genome`). Masking was 87–88 % per B-subgenome chromosome and 91–92 % per C-subgenome chromosome, **90.6 % overall** (4.46 of 4.92 Gb).

## 2. Protein evidence: `protein_db`

Concatenates every file in `protein_files` and keeps only the first word of each header.

***P. minor*:** *Lolium rigidum* (54,112) + OrthoDB Viridiplantae (5,310,477) = **5,364,589 proteins** (2.4 GB).

> A single related species is not enough for BRAKER's ProtHint. Include a broad set such as OrthoDB.

## 3. Iso-Seq evidence: `isoseq_fasta` → `minimap2`

| Rule | Tool | Output |
|---|---|---|
| `isoseq_fasta` | `samtools fasta` (BAM input) or passthrough (FASTA/FASTQ) | `braker_inputs/isoseq_reads.fa.gz` (temporary with `braker3`; kept with `braker4`) |
| `minimap2` | `minimap2 -ax splice:hq -uf -I 16G` (2.26) → `samtools sort` (1.19) | `braker_inputs/isoseq.minimap2.bam` (+ `.bai`, or `.csi` for very large chromosomes), `isoseq.flagstat.txt` |

With **`braker4`** the `minimap2` rule does not run. The FASTA goes into BRAKER4's `samples.csv` (`isoseq_fastq`), and BRAKER4 aligns it itself with the same `splice:hq` preset.
- With Illumina also present, this is BRAKER4's **dual mode**: one GeneMark-ETP run with the short-read BAMs and the Iso-Seq BAM (`--long_bam`, StringTie `--mix`).
- *A. palmeri*: UTRs on both ends rose from 53.4 % to 64.4 % of transcripts, and the median 3′ UTR from 70 to 230 bp. BUSCO was unchanged at 98.7 % ([Figuring out, test 13](Figuring-Out-Amaranthus-BRAKER4#test-13-run-2-end-to-end-snakefile-edta--braker4-dual)).

These are exactly the minimap2 options the BRAKER documentation requires for long reads. Use **reads** (FLNC or HiFi), not collapsed transcripts.

***P. minor*:** 4,116,976 FLNC reads → **99.84 % primary mapped**. There were also 2.6 M secondary alignments, which is expected: a read also aligns to the homeolog in the other subgenome. The step took 10 min on 32 threads with a 31 GB peak RAM.

## 4. Gene prediction: `augustus_config` → `braker`

**One genome-wide BRAKER run**, which trains a single GeneMark model and a single AUGUSTUS model for the whole genome:

```bash
braker.pl --genome=<softmasked> --prot_seq=braker_inputs/proteins.faa \
          --bam=braker_inputs/isoseq.minimap2.bam \
          --species=<braker_species> --workingdir=braker_outputs \
          --AUGUSTUS_CONFIG_PATH=braker_inputs/augustus_config --threads=48 --gff3
```

- With `isoseq_reads` set: container `teambraker/braker3:isoseq`, **ETP mode (BRAKER3)**. The GeneMark-ETP fork assembles the long reads with StringTie.
- With `isoseq_reads: ""`: container `teambraker/braker3:latest`, **EP mode (BRAKER2)**, proteins only.
- `augustus_config` copies the container's AUGUSTUS config to a writable location, which BRAKER needs for training.
- `scripts/genemark_cleanup.sh` runs in the background and keeps the file count under control (see [TROUBLESHOOTING #2](Troubleshooting#2-scratch-file-quota-explodes-during-braker-genemark)).

Main outputs in `braker_outputs/`: `braker.gtf`, `braker.aa`, `braker.codingseq`, `braker.gff3`, `braker.log`, `hintsfile.gff`, `GeneMark-ETP/`, `Augustus/`. The trained model is in `braker_inputs/augustus_config/species/<braker_species>`.

***P. minor* (whole genome, 48 threads, 400 GB):**

| | BRAKER3 + Iso-Seq | BRAKER2 (proteins only) |
|---|---|---|
| Mode in `braker.log` | ETP (BRAKER3) | EP (BRAKER2) |
| AUGUSTUS accuracy, initial → optimized | 0.732 → **0.754** | 0.748 → 0.764 |
| Wall-clock | **10 h 50 min** | 15 h 56 min |
| Genes / transcripts | **44,965 / 49,216** | 96,759 / 102,236 |

The earlier per-chromosome BRAKER2 run, with *Lolium* proteins only, had AUGUSTUS accuracy of just 0.21–0.42.

### BRAKER4 (`predictor: braker4`)

[BRAKER4](https://github.com/Gaius-Augustus/BRAKER4) is a Snakemake workflow with one container per tool, not a single `braker.pl`. The `braker` rule:

1. writes BRAKER4's `samples.csv` and `config.ini` in `braker4_run/`, with [`scripts/braker4_setup.py`](https://github.com/danifilho/IWGC_annotation_v3/blob/main/structural/scripts/braker4_setup.py):
   - the soft-masked genome goes in both `genome` and `genome_masked`, so BRAKER4 does not mask it again;
   - the protein DB, the trimmed RNA-seq pairs (`rnaseq_dir`) and the BUSCO lineage name are filled in;
   - `config.ini` is BRAKER4's `config.ini.example` with `cpus_per_task = braker_threads` and the `braker4_config` overrides.
2. runs BRAKER4's Snakemake in `braker4_run/`:
   - it uses BRAKER4's own environment (`braker4_env`) and SLURM profile (`braker4_profile`);
   - it allows at most `braker4_jobs` jobs × `braker_threads` CPUs at a time;
   - BRAKER4 resumes where it stopped when the rule is rerun.
3. copies `braker.gtf` / `braker.aa` and BRAKER4's `quality_control/` to `braker_outputs/`.

With RNA-seq and proteins, BRAKER4 runs:
- HISAT2 on every library;
- **GeneMark-ETP** (StringTie + GeneMarkS-T + ProtHint);
- AUGUSTUS training and optimization, then prediction;
- TSEBRA;
- BUSCO/compleasm.

The rule runs on the orchestrator job (`run_structural_braker4.sb`), which itself uses only 2 CPUs. Every other rule is its own SLURM job (`profiles/slurm`).

`braker4_results` points to a BRAKER4 run that already finished (its `output/<sample>/results`). The `braker` rule then only copies its files, and the rest of the pipeline gives that run IWGC IDs.

***A. palmeri*** (384 Mb, 21 Illumina libraries + OrthoDB Viridiplantae, Run 1):
- **11 h 40 min**;
- 24,442 genes / 29,665 transcripts;
- AUGUSTUS after optimization: nucleotide Sn 96.7 % / Sp 85.5 %, exon Sn 86.7 % / Sp 82.8 %;
- BUSCO `embryophyta_odb12` **C 98.7 %**, against 98.8 % for the genome itself.

Details in [Figuring out: *A. palmeri*](Figuring-Out-Amaranthus-BRAKER4).

## 5. Lab-format GFF3: `finalize_gff3`

[`scripts/finalize_gff3.py`](https://github.com/danifilho/IWGC_annotation_v3/blob/main/structural/scripts/finalize_gff3.py) turns `braker.gtf` into a clean GFF3 that follows the **IWGC/lab ID scheme**. `braker.gtf` mixes AUGUSTUS, GeneMark.hmm3 and GeneMarkS-T records.

```
Chr01C  BRAKER3  gene  1429105 1430284 . - . ID=PhaMiChr01Cg000010;Name=PhaMiChr01Cg000010
Chr01C  BRAKER3  mRNA  1429105 1430284 . - . ID=PhaMiChr01Cg000010-mRNA-1;Name=PhaMiChr01Cg000010-mRNA-1;Parent=PhaMiChr01Cg000010;braker_id=g4474.t1
Chr01C  BRAKER3  exon  1429893 1430284 . - . ID=PhaMiChr01Cg000010-mRNA-1:1;Parent=PhaMiChr01Cg000010-mRNA-1
Chr01C  BRAKER3  CDS   1429893 1430284 . - 0 ID=PhaMiChr01Cg000010-mRNA-1:cds;Parent=PhaMiChr01Cg000010-mRNA-1
```

- **Gene order:** genome FASTA order, then start coordinate.
- **Gene IDs:** `<species><seqid>g<NNNNNN>`, with the counter increasing **by 10 across the whole genome** and never reset per chromosome.
- **Transcripts:** isoforms are `-mRNA-1..n`, ordered by start coordinate; `braker_id=` keeps the original BRAKER ID.
- **Internal stops:** with `drop_internal_stop_models: true`, transcripts whose `braker.aa` protein has an internal stop (a few GeneMark.hmm3 models) are dropped **before** numbering, and listed in `<SP>.v3.excluded_internal_stop.txt`.
- **Exons and CDS:** BRAKER predicts no UTRs, so exons equal CDS. Stop codons are folded into the CDS whenever a source omits them.
- **CDS phase:** computed from the cumulative coding length, **starting from the GTF frame of the 5′-most CDS**. That frame is 0 for complete models, and 1 or 2 for the few GeneMark models that start mid-codon (partial at the 5′ end).
  - Before 2026-10-27 the first phase was always 0, so those partial models were translated in the wrong frame.
  - *A. palmeri*: 8 of 29,665 models were affected (5 with internal stops); the fix changes only the phase column.
  - *P. minor*: the released GFF3 has 6 CDS not ×3 and 1 internal stop of 49,216, which includes such models.
- **Column 2** is `BRAKER3` or `BRAKER4`, depending on `predictor`.

***P. minor*:** 44,965 genes, 49,216 mRNAs, 0 warnings. The released GFF3 was produced before the internal-stop filter existed; it contains 1 such model.

## 6. Sequences and statistics: `extract_sequences`

`gffread -S -x -y` (gffread 0.12.7) extracts sequences. Then `postprocess_proteins.sh` strips the terminal `*` and builds the longest-isoform set, and `gene_set_stats.sh` writes the statistics.

| Output | Content |
|---|---|
| `final_outputs/<SP>.v3.gff3` | final annotation |
| `<SP>.v3.proteins.fa` / `<SP>.v3.cds.fa` | all isoforms, same IDs and order as the GFF3 |
| `<SP>.v3.longest.proteins.fa` | one protein per gene |
| `<SP>.v3.stats.txt` | counts, single-exon %, exons per transcript, median protein length, sanity checks, genes per sequence, BRAKER mode and accuracy |

***P. minor*:**

| Metric | v3 | What it tells you |
|---|---|---|
| Single-exon transcripts | **25.3 %** | 20–30 % is typical for grasses; above 50 % suggests fragments or TE ORFs |
| CDS exons per transcript | **5.29** | |
| Median protein length (longest isoform / all isoforms) | **353 / 358 aa** | Below about 250 aa suggests fragmented models |
| Internal stop / not starting with M / CDS not ×3 | 1 / 3 / 6 (of 49,216) | Edge cases |

Genes per chromosome: C subgenome 21,137, B subgenome 23,776, Chr00 52. Full table in [`results/PhaMi/structural/`](https://github.com/danifilho/IWGC_annotation_v3/tree/main/results/PhaMi/structural/).

## 7. Completeness: `busco`

`busco -m proteins --offline` (BUSCO 5.8.2) on the longest-isoform proteins, after dropping proteins longer than `busco_max_protein_length` (see [TROUBLESHOOTING #16](Troubleshooting#16-busco-reports-0-c0-f0-m100)). The run directory is archived as `busco_outputs/busco_<SP>.tar.gz`, because BUSCO leaves about 10 k small files.

***P. minor*, `poales_odb10` (n = 4,896):**

| Annotation | C [S, D] | F | M |
|---|---|---|---|
| **v3 (this pipeline)** | **95.9 % [18.6, 77.3]** | 0.2 % | 3.9 % |
| MAKER v2 (IWGC_Structural) | 96.1 % [17.6, 78.4] | 1.5 % | 2.5 % |
| BRAKER2, 1 model, full proteins (control) | 71.5 % [16.8, 54.7] | 5.4 % | 23.1 % |
| Earlier BRAKER2 run: 15 per-chromosome models, *Lolium* only | 67.7 % [23.0, 44.7] | 2.3 % | 30.1 % |

A high D is expected for an allopolyploid, because both homeologs are annotated.

---

## Resources and runtime (*P. minor*, 4.9 Gb)

| Step | CPUs | Peak RAM | Wall-clock |
|---|---|---|---|
| minimap2 + sort | 32 | 31 GB | 10 min |
| BRAKER3 (ETP) | 48 | < 400 GB requested | 10 h 50 min |
| finalize + gffread | 1 | < 4 GB | ~1 min |
| BUSCO | 16 | < 64 GB | ~10 min |

For comparison, MAKER v2 needed about 5 days of wall-clock and roughly 12–13 k CPU-hours across about 30 per-chromosome jobs (repeat masking excluded from both).
