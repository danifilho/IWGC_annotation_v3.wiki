# Figuring out

This section is a lab notebook. It is where we put **work in progress**: tests, comparisons, dead ends and decisions that are not part of the finished pipeline yet. Pages here can be messy and can change every day. When something here is settled, it moves to the regular pages (Setup, Pipelines, Troubleshooting).

Each entry says what we tried, why, the exact commands, where the files are, and what happened.

## Open topics

| Topic | Started | Status |
|---|---|---|
| [*Amaranthus palmeri*: BRAKER4](Figuring-Out-Amaranthus-BRAKER4) | 2026-10-23 | 13 tests. **Final AmaPa v3 in `Weed_lab/Amaranthus/AmaPa_v3/`**: Run 2 (Iso-Seq) + UTRs + 671 Helixer genes, 25,364 genes, BUSCO 98.8 %, 73.8 % of mRNAs with both UTRs. Functional annotation done (test 14): 96.6 % of proteins named, functional GFF3 in the v1 layout. Next: STAR |
| [*Alopecurus myosuroides* (blackgrass)](Figuring-Out-Alopecurus) | 2026-12-02 | BASF and BAYER assemblies annotated separately (BRAKER4 dual + Helixer + UTRs). Structural and functional done and delivered (2026-12-22) |
| [*Phalaris minor* and *Convolvulus arvensis*: BRAKER4 v3](Figuring-Out-PhaMi-ConAr) | 2026-12-20 | Both re-annotated from scratch with the pipeline (BRAKER4 IsoSeq mode + Helixer + UTRs, then functional). *P. minor* done and in Weed_lab (P12); *C. arvensis* structural done (59,093 genes, BUSCO 99.7 %), functional running (P13) |
| Portable setup (`setup.sh`) | 2026-12-04 | End-to-end test passed (see below). Sylabs Cloud gone → public images + recipes |
| Weed_lab layout | 2026-12-20 | Done: AmaPa, AloMy BASF/BAYER, PhaMi, ConAr in one layout (`genome/`, `evidence/`, `<SP>_v<N>/`, `intermediate/`); table on [Home](Home) |
| [ncRNA genes](Figuring-Out-ncRNA) | 2026-12-09 | Optional `ncrna: true` (BRAKER4 `run_ncrna` tools) writes `<SP>.v3.with_ncRNA.gff3`; `<SP>.v3.gff3` unchanged. AmaPa: 6,347 ncRNA genes (3,701 rRNA, 988 tRNA, 447 snoRNA, 141 snRNA, 79 pre_miRNA, 970 lncRNA, 21 other); coding lines identical, valid GFF3. On `main` (`3cb59ef`) |
| [SignalP and TargetP](Figuring-Out-SignalP-TargetP) | 2026-12-22 | The SignalP licence does not allow distribution. Tested on 7,635 proteins with experimental evidence: TargetP 2.0 (public download, same results as our copy) is as good as SignalP; DeepSig finds fewer. TargetP by default, SignalP optional: done on the branch `signalp-optional`, AmaPa results identical; not on `main` yet |
| [Adding the lncRNA pipeline to the IWGC pipeline](Figuring-Out-lncRNA) | 2026-12-22 | Dedicated lncRNA pipeline (StringTie, FEELnc filter, CPAT, PlantLncBoost, LncFinder) as an optional module (`setup.sh --lncrna`, branch `lncrna-module`, not on `main`). Original scripts tested on 20 *A. thaliana* libraries: 557 lncRNAs, 75% also in the author's full run. The Snakemake port gives the same 557. Next: *A. palmeri* |
| [Helixer](Figuring-Out-Helixer) | 2026-11-05 | 4 tests. Runs on CPU too (identical models, ~2.3× slower than a V100S). TSEBRA adds 392–671 supported Helixer genes to AmaPa Run 2 (+1–2 BUSCOs). Optional `helixer: true` branch in the Snakefile: end-to-end test passed (25,364 genes, BUSCO 98.8 %). `add_utrs`: BRAKER + Helixer UTRs labelled by source in column 2 (73.8 % of mRNAs with both UTRs). On `main` (`444231e`) |

## Closed topics

_None yet._

---

## Portable setup test (2026-12-04)

**Why.** The pipeline must run on any Linux machine with conda + Singularity/Apptainer, not only on MSU HPCC.

**How.** Fresh folder `/mnt/gs21/scratch/dasilvaf/IWGC_annotation/portable_test/`, one SLURM job used as a plain 32-core machine (only `conda` on PATH, `--executor local`). The compute node runs Apptainer 1.4.1 with no configured library remote and no `/etc/subuid` entry, so it behaves like a generic machine.

```bash
bash repo/setup.sh --project project --species AmaTe --genome data/AmaPa_Chr17A.fa \
  --helixer --utrs --busco-lineage embryophyta_odb12 --iwgc-db <Weed_lab>/software/IWGC_functional_databases \
  --databases-from <AmaPa functional>/databases --images-from images_from --signalp-targetp buildtest/external \
  --executor local --cores 32
cd project/structural && ./run.sh && cd ../functional && ./run.sh
```

| Run | Job | Result / fix |
|---|---|---|
| 1 | 22299456 | Docker pulls failed: the cache was in `$HOME` (over quota) → caches in `<project>/tmp`. `library://` pulls failed: no library remote. Helixer model download failed: target folder missing |
| 2 | 22300265 | `library.sylabs.io` does not resolve at all (also from outside MSU): **the Sylabs Cloud library is gone**, so nobody can pull the old functional images. EDTA build failed under `--fakeroot` |
| builds | 22300396, 22300612, 22300830 | With `--fakeroot --ignore-fakeroot-command`: EDTA OK; SignalP/TargetP OK after fixing the recipe test (`-version` exits 1); MultiLoc2 failed in `apt`/`dpkg` (no subuid) → recipe without apt (python:2.7.18 + LIBSVM 3.24 + BLAST+ 2.9.0 built/downloaded) OK |
| equivalence | 22300945 + manual | MultiLoc2 new vs old image: 20 of 20 predictions identical. MMseqs2 13-45111 (biocontainers) vs old commit `ad5837b`: 500 proteins against the herbicide-resistance set, the same 647 hits |
| 3 | 22300966 | **Passed**: setup 11 min (pulls 9 public images, builds EDTA, MultiLoc2, SignalP/TargetP, downloads the BUSCO lineage and the Helixer model), structural 2 h 58 min, functional 2 h 30 min, 0 failed rules |

Run 3 results (Chr17A, BRAKER3 EP mode, proteins only): 1,845 genes, 2,022 mRNAs, 573 with Helixer UTRs; Helixer added no gene (with protein hints only, no Helixer model passed TSEBRA's intron support; with RNA-seq AmaPa got 671); functional: 1,614 genes with an NCBI hit, 1,508 with a GeneID, 1,386 with an InterPro match.

Commit `20b11c9`.
