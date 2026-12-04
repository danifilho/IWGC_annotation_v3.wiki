# Installation and setup

Everything needed before the first run: software, container images (with verified versions), input data, databases, and the working-directory layout. The short version is in the [README](https://github.com/danifilho/IWGC_annotation_v3#readme).

## 1. Software

| Software | Version used | Notes |
|---|---|---|
| Snakemake | 9.13.7 | conda env (`iwgc`); also needs `biopython` 1.86 and `pandas` 2.3.3 |
| SingularityCE / Apptainer | SingularityCE 4.1.2 (Apptainer 1.4.1 also used for pulls) | |
| SLURM | — | optional; the `run_*.sb` wrappers run Snakemake on a single node |
| Python | 3.13 (host) | only the standard library is used by the host-side scripts |

```bash
conda create -n iwgc -c conda-forge -c bioconda snakemake=9.13.7 biopython pandas
```

**Hardware used for a 4.9 Gb genome:**
- Structural: 1 node, 64 CPUs, 400 GB RAM. BRAKER itself uses 48 threads.
- Functional: 1 node, 64 CPUs, 250 GB RAM.

Plan for a scratch **file** quota as well as space; see [TROUBLESHOOTING #2](Troubleshooting#2-scratch-file-quota-explodes-during-braker-genemark).

---

## 2. Container images

All images go in `images/` inside each working directory, **with the file names below**. Library images are unsigned, so pull them with `-U`.

### Structural

| File in `images/` | Pull command | Tools inside (verified versions) |
|---|---|---|
| `braker3_isoseq.sif` | `singularity pull braker3_isoseq.sif docker://teambraker/braker3:isoseq` | BRAKER 3.0.8, GeneMark-ETP (long-read StringTie fork), AUGUSTUS 3.5.0, StringTie 2.2.1, DIAMOND 2.0.15, TSEBRA 1.1.2.4, samtools 1.13 |
| `braker3.sif` (only for protein-only runs) | `singularity pull braker3.sif docker://teambraker/braker3:latest` | BRAKER 3.0.8, AUGUSTUS 3.5.0, GeneMark-ETP/EP, TSEBRA |
| `minimap2.sif` | `singularity pull minimap2.sif docker://staphb/minimap2:2.26` | minimap2 2.26-r1175 |
| `samtools.sif` | `singularity pull samtools.sif docker://staphb/samtools:1.19` | samtools 1.19 |
| `gffread.sif` | `singularity pull -U gffread.sif library://danifilho/functional_annotation_images/gffread:latest` | gffread 0.12.7 |
| `busco.sif` | `singularity pull busco.sif docker://ezlabgva/busco:v5.8.2_cv1` | BUSCO 5.8.2 |
| `busco_v6.1.0.sif` (`*_odb12` lineages, set `busco_image`) | `singularity pull busco_v6.1.0.sif docker://ezlabgva/busco:v6.1.0_cv2` | BUSCO 6.1.0 |
| `EDTA.sif` (masking) | copy `Weed_lab/projects/Run_EDTA/images/EDTA_1.9.6.sif` | EDTA 1.9.6 (`quay.io/biocontainers/edta:1.9.6` + GNU grep/sed/gawk/findutils; the plain biocontainers image has busybox grep and fails) |
| `bedtools.sif` (masking) | `singularity pull bedtools.sif docker://quay.io/biocontainers/bedtools:2.31.1--h13024bc_3` | bedtools 2.31.1 |

**BRAKER4** (`predictor: braker4`) is not one image: clone [Gaius-Augustus/BRAKER4](https://github.com/Gaius-Augustus/BRAKER4), install its Snakemake 8.18.2 + `snakemake-executor-plugin-slurm` in a separate environment, and make a SLURM profile; BRAKER4 pulls its own per-tool containers. Setup notes for MSU HPCC: [Figuring out: *A. palmeri*](Figuring-Out-Amaranthus-BRAKER4#installing-braker4).

**Helixer** (optional, `helixer: true`):

| File in `images/` | Pull command | Notes |
|---|---|---|
| `helixer.sif` | `singularity pull helixer.sif docker://gglyptodon/helixer-docker:helixer_v0.3.7_cuda_12.2.2-cudnn8_1` | Helixer 0.3.7; runs on a GPU when the node has one, else on the CPU |

Helixer downloads its model on the first run (needs internet). For offline nodes fetch it once with `singularity exec images/helixer.sif fetch_helixer_models.py --lineage land_plant --custom-path <dir>` and set `helixer_model_dir: <dir>` (add it to `extra_binds` if it is outside `volume_name`).

### Pre-processing

| File in `--images` | Pull command | Tools inside |
|---|---|---|
| `fastqc.sif` | `singularity pull fastqc.sif docker://quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0` | FastQC 0.12.1 |
| `fastp.sif` | `singularity pull fastp.sif docker://quay.io/biocontainers/fastp:1.4.0--h43da1c4_0` | fastp 1.4.0 |
| `multiqc.sif` | `singularity pull multiqc.sif docker://quay.io/biocontainers/multiqc:1.35--pyhdfd78af_2` | MultiQC 1.35 |

### Functional

Source: [library://danifilho/functional_annotation_images](https://cloud.sylabs.io/library/danifilho/functional_annotation_images).

| File in `images/` | Pull command | Tools inside (verified versions) |
|---|---|---|
| `agat.sif` | `singularity pull -U agat.sif library://danifilho/functional_annotation_images/agat:latest` | AGAT 1.4.0 (longest isoform only) |
| `gffread.sif` | `singularity pull -U gffread.sif library://danifilho/functional_annotation_images/gffread:latest` | gffread 0.12.7 |
| `mmseqs2.sif` | `singularity pull -U mmseqs2.sif library://danifilho/functional_annotation_images/mmseqs2:latest` | MMseqs2 (commit `ad5837b3444728411e6c90f8c6ba9370f665c443`) |
| `iprscan.sif` | `singularity pull -U iprscan.sif library://danifilho/functional_annotation_images/iprscan:latest` | InterProScan 5.77-108.0 |
| `hmmer3.sif` | `singularity pull -U hmmer3.sif library://danifilho/functional_annotation_images/hmmer3:latest` | HMMER 3.3 |
| `sigtarp.sif` | `singularity pull -U sigtarp.sif library://danifilho/functional_annotation_images/sigtarp:latest` | SignalP 5.0b, TargetP 2.0 |
| `multiloc2_v3.img` | `singularity pull -U multiloc2_v3.img library://danifilho/functional_annotation_images/multiloc2:latest` | MultiLoc2 (Python 2.7.18) |
| `samtools.sif` | `singularity pull -U samtools.sif library://danifilho/functional_annotation_images/samtools:latest` | samtools 1.19.2 |

> Versions were read from inside each image (`--version`) on 2026-10-21. `:latest` and `dfam/tetools` tags can move; check `--version` after pulling a new copy.

---

## 3. Input data and databases

### Structural evidence (`structural/inputs/`)

| Input | Example (*P. minor*) | Notes |
|---|---|---|
| Genome FASTA | `phalaris_swapped.fasta`, 4.92 Gb, 15 sequences | Simple headers only (no spaces). |
| Close-relative proteins | *Lolium rigidum* (APGP/CSIRO), 54,112 | |
| Broad protein set | [OrthoDB Viridiplantae](https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/), 5.3 M | **Required in practice**: BRAKER's ProtHint needs it. |
| Iso-Seq reads | `*.flnc.bam` from `isoseq refine`, 4.1 M reads | Also accepted: FASTA/FASTQ(.gz) of FLNC or HiFi reads. **Not** collapsed transcripts. |
| BUSCO lineage | `busco_downloads/lineages/poales_odb10` | Download beforehand; compute nodes run BUSCO `--offline`. |

Download OrthoDB Viridiplantae and a BUSCO lineage:
```bash
wget https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Viridiplantae.fa.gz && gunzip Viridiplantae.fa.gz
singularity exec images/busco.sif busco --download poales_odb10    # creates busco_downloads/
```

### Functional databases (`functional/databases/`)

| Path | Content | Used by |
|---|---|---|
| `current/GenomesDatabase.v1.fixed.prot` | IWGC NCBI protein set (5.99 M proteins), **already repaired**: the original `GenomesDatabase.v1.prot` merges 49,542 proteins into one record ([TROUBLESHOOTING #28](Troubleshooting#28-most-ncbi-best-hits-are-the-same-id-aa049522-ra)). Lab copy: `Weed_lab/software/IWGC_functional_databases/current/` | MMseqs2 `ncbi`: descriptions in the TSV and in the GFF3 `Note` |
| `herb_res_prots/total_KO_labeled.fasta` | herbicide-resistance KO protein set (6,641 proteins). Lab copy: `Weed_lab/software/IWGC_functional_databases/herb_res_prots/` | MMseqs2 `herbres` |
| `mmseqs_db/uniref50` | UniRef50 MMseqs2 database (`mmseqs databases UniRef50 ...`) | MMseqs2 `uniref` |
| `Pfam-A.hmm` (+ `hmmpress` files) | Pfam-A HMMs | `hmmscan` |
| `interproscan-5.77-108.0/data` | InterProScan data release **matching the image** (5.77-108.0) | InterProScan |

The two IWGC databases are not public: take them from the lab folder (`/mnt/ufs18/rs-028/Weed_lab/software/IWGC_functional_databases/`, README + md5sums). The other three are public; download them once:
```bash
cd functional/databases
cp -r /mnt/ufs18/rs-028/Weed_lab/software/IWGC_functional_databases/{current,herb_res_prots} .
# UniRef50 as an MMseqs2 database
mkdir -p mmseqs_db && singularity exec -B $PWD ../images/mmseqs2.sif mmseqs databases UniRef50 mmseqs_db/uniref50 tmp_mmseqs --threads 16
# Pfam-A
wget https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz && gunzip Pfam-A.hmm.gz
singularity exec -B $PWD ../images/hmmer3.sif hmmpress Pfam-A.hmm
# InterProScan data: the data/ folder of the release that matches the image (5.77-108.0)
wget https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.77-108.0/interproscan-5.77-108.0-64-bit.tar.gz
tar -xzf interproscan-5.77-108.0-64-bit.tar.gz    # creates interproscan-5.77-108.0/ (data/ is what the pipeline binds)
```
Follow the InterProScan installation notes for the release (they index the HMM files with `setup.py` after unpacking).

Setting up a second working directory? Hard-link the databases instead of copying them. On the same filesystem this costs neither space nor file quota:
```bash
cp -al /path/old_workdir/databases /path/new_workdir/databases
```

---

### Repairing the NCBI database (only for the original file)

The lab copy above is already repaired. Starting from the original IWGC `GenomesDatabase.v1.prot` (glued FASTA headers that merge 49,542 proteins into one record, [Troubleshooting #28](Troubleshooting#28-most-ncbi-best-hits-are-the-same-id-aa049522-ra)), repair it once, and point `config.yaml` at the repaired copy:
```bash
python3 scripts/fix_fasta_headers.py databases/current/GenomesDatabase.v1.prot databases/current/GenomesDatabase.v1.fixed.prot
# records: 5989485  glued headers repaired: 49541  missing first '>' added: 1
```
If the database directory is shared with another workdir as hard links, delete the hard-linked `GenomesDatabase.v1.fixed.prot` first, so that the original file is not modified.

### NCBI GeneIDs (optional)

Nothing to set up: the `ncbi_geneid` rule fills the GeneID field of `Dbxref` during the run. It streams NCBI `gene2refseq` (~2.4 GB, not stored), so the node needs internet; for an offline node download `https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2refseq.gz` once and set `ncbi_gene2refseq` to its path. Optionally list the species' v1 functional GFF3 in `ncbi_geneid_previous_gffs` ([Configuration](Configuration)).

A working directory made before this rule existed (Snakemake `--rerun-triggers mtime`) does not see the new input: run `snakemake ... --forcerun functional_gff` once.

## 4. Working directories

Each module runs in its **own working directory** (`volume_name`). Everything the containers read must be a **real file or hard link inside it**; see [TROUBLESHOOTING #1](Troubleshooting#1-genome-file--does-not-exist-inside-a-container).

```
structural_workdir/                     functional_workdir/
├── Snakefile                           ├── Snakefile
├── config.yaml                         ├── config.yaml
├── run_structural.sb                   ├── run_functional.sb
├── scripts/                            ├── scripts/
├── images/      (structural images)    ├── images/      (functional images)
├── inputs/      genome, proteins,      ├── inputs/      genome + <SP>.v3.gff3
│                Iso-Seq reads          └── databases/   (see above)
└── busco_downloads/lineages/<lineage>/
```

```bash
git clone https://github.com/danifilho/IWGC_annotation_v3.git
mkdir -p $SCRATCH/PhaMi_v3 && cd $SCRATCH/PhaMi_v3
cp -r IWGC_annotation_v3/structural structural
cp -r IWGC_annotation_v3/functional functional
# then: pull images into */images, place inputs, edit both config.yaml files
```

---

