# Figuring out: ncRNA genes

[← Figuring out](Figuring-Out)

The v3 GFF3 has protein-coding genes only. This page adds non-coding RNA genes as an **option**: `<SP>.v3.gff3` stays the same, and `ncrna: true` also writes `<SP>.v3.with_ncRNA.gff3`. The tools and settings are the ones of BRAKER4's `run_ncrna` (the `inc_ncrna` option): tRNAscan-SE, barrnap and Infernal for tRNA, rRNA, snRNA and snoRNA loci, and FEELnc for lncRNAs. FEELnc's lncRNA calls are the weakest part, so they sit behind a second option, `ncrna_lncrna`.

**Status (2026-12-09)**
- **Pipeline:** rules `ncrna_*` in the structural Snakefile, on `main` since `3cb59ef`. Documented in [Structural pipeline 5c](Structural-Pipeline#5c-optional-ncrna-genes-ncrna_) and [Configuration](Configuration). `setup.sh --ncrna` / `--lncrna` pull the images and download Rfam.
- **Test on *A. palmeri*:** 6,347 ncRNA genes added next to the 25,364 coding genes. The coding lines are byte-identical to `AmaPa.v3.gff3`, and `gt gff3validator` accepts the file ([N2](#n2-amapa-whole-genome)).

---

## Results at a glance

| Class | Source | Predicted | Dropped: > 50 % on coding exons | Dropped: same locus as another ncRNA | Kept (transcripts) | Genes |
|---|---|---|---|---|---|---|
| rRNA | pybarrnap | 3,743 | 77 | 0 | 3,666 | 3,666 |
| rRNA | Infernal | 3,241 | 65 | 3,141 | 35 | 35 |
| tRNA | tRNAscan-SE | 1,017 | 29 | 0 | 988 | 988 |
| snoRNA | Infernal | 456 | 9 | 0 | 447 | 447 |
| snRNA | Infernal | 144 | 3 | 0 | 141 | 141 |
| pre_miRNA | Infernal | 83 | 4 | 0 | 79 | 79 |
| ncRNA (other Rfam genes) | Infernal | 18 | 3 | 0 | 15 | 15 |
| ribozyme | Infernal | 4 | 0 | 0 | 4 | 4 |
| antisense_RNA | Infernal | 6 | 4 | 0 | 2 | 2 |
| lnc_RNA | FEELnc | 1,544 | 84 | 1 | 1,459 | 970 |
| **Total** | | | | | | **6,347** |

Left out on purpose: 463 tRNAscan-SE pseudogenes; 1,624 Rfam tRNA hits (tRNAscan-SE predicts tRNAs); Rfam families that are not genes (42 `Cis-reg`, 91 `Intron`).

## Contents

- [N1. What BRAKER4 runs](#n1-what-braker4-runs)
- [N2. AmaPa whole genome](#n2-amapa-whole-genome)
- [N3. Notes](#n3-notes)

---

## N1. What BRAKER4 runs

BRAKER4's `run_ncrna` step (`inc_ncrna=1`), reproduced here with the same versions and flags:

| Tool | Version | Command |
|---|---|---|
| tRNAscan-SE | 2.0.12 | `tRNAscan-SE -E --thread N -q --forceow -o txt --gff gff` |
| pybarrnap | 0.5.1 | `pybarrnap --kingdom euk --threads N` |
| Infernal | 1.1.5 | `cmscan --cut_ga --rfam --nohmmonly --clanin Rfam.clanin --fmt 2 --tblout` against Rfam (15.1 here) |
| FEELnc | 0.2 | `FEELnc_filter.pl --monoex=-1 --size=200`, `FEELnc_codpot.pl --mode=shuffle`, `FEELnc_classifier.pl` |

BRAKER4 then drops ncRNAs with more than half of their length on coding exons, and resolves loci found by two tools in the order rRNA > tRNA > Infernal > lncRNA. `scripts/add_ncrna.py` does the same.

The steps run as separate rules here, not inside BRAKER4. That way they work with `braker4_results` (an existing BRAKER4 run), with the Helixer branch and with the UTRs, and do not change the coding genes.

## N2. AmaPa whole genome

Inputs: the final AmaPa v3 run (`Amaranthus/v3_structural_helixer_test`, its `AmaPa.v3.gff3` = `AmaPa_v3_final`), hard-linked into `Amaranthus/v3_structural_ncrna` on scratch; Iso-Seq FLNC reads for the lncRNA transcripts. Config: `ncrna: true`, `ncrna_lncrna: true`.

**Runs and fixes**

| Step | SLURM jobs | Time | Note |
|---|---|---|---|
| tRNAscan-SE / pybarrnap | 22623481 / 22623482 | 7 min / 6.5 min | |
| cmscan, whole genome, 32 threads, 32 GB | 22623479 | 6 h 13 min, **failed** | out of memory, not finished |
| cmscan, 10 chunks × 8 threads | 22644945–22644954 | 48 min – 3 h 30 min each | peak 28 GB in one chunk, 3–4 GB in most |
| Iso-Seq → minimap2 → StringTie `-L` | 22624673, 22624697, 22625449 | ~11 min | 29,913 transcripts |
| FEELnc filter + codpot + classifier | 22638403 | 28 min | first try (22625480) failed: `FEELNCPATH` must be set (`/usr/local` in the image) |
| merge (`add_ncrna.py`) | 22657431 | 29 s | |

After the out-of-memory failure, `ncrna_cmscan` was changed: `ncrna_split` cuts the genome into `ncrna_cmscan_chunks` (10) files of about equal size, largest sequences first. Each file is one cmscan job with `ncrna_cmscan_threads` (8). With `--cut_ga`, a hit is kept by its bit score, so the split does not change the hits. `-Z` is set to the size of the whole genome (both strands), so the E-values in the table are the same as in a single run. Whole cmscan step: 3 h 49 min wall time.

**Checks on `AmaPa.v3.with_ncRNA.gff3`**
- All non-ncRNA lines are identical, and in the same order, to `AmaPa.v3.gff3` (446,834 lines, `cmp`).
- `gt gff3validator` (GenomeTools): "input is valid GFF3", as for `AmaPa.v3.gff3`.
- Overlap of the kept ncRNAs with coding exons (by transcript):

| Class | Transcripts | Touch a coding exon | Same strand | Largest fraction on coding exons |
|---|---|---|---|---|
| rRNA | 3,701 | 523 | 273 | 0.50 |
| lnc_RNA | 1,459 | 114 | 0 | 0.50 |
| tRNA | 988 | 6 | 4 | 0.48 |
| snRNA | 141 | 2 | 1 | 0.08 |
| snoRNA | 447 | 1 | 0 | 0.03 |
| other classes | 100 | 0 | 0 | 0 |

## N3. Notes

- **rRNA:** 2,932 of the 3,701 rRNAs are on `Chr00A` (unplaced sequence); the next are `Chr05A` (470) and `Chr09A` (248), likely the rDNA arrays. The 523 rRNAs that touch a coding exon are on the same three sequences (336 on `Chr00A`, 143 on `Chr05A`, 40 on `Chr09A`, 1 elsewhere): coding gene models inside rDNA arrays are worth checking.
- **lncRNA:** FEELnc keeps no lncRNA on the same strand as a coding exon (by design). Its calls depend on the transcripts (here StringTie on Iso-Seq) and on codpot's shuffle mode, so they are less reliable than the other classes. With `ncrna_lncrna: false` they are not added; re-running only the merge is cheap (seconds) if the other outputs exist.
- **Resources:** the SLURM profile from `setup.sh` gives `ncrna_cmscan` 48 GB per chunk (peak seen: 28 GB at 8 threads).
