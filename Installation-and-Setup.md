# Installation and setup

Everything needed before the first run: software, container images (with verified versions), input data, databases, and the working-directory layout. The short version is in the [README](https://github.com/danifilho/IWGC_annotation_v3#readme).

## 0. Quick start: `setup.sh`

`setup.sh` (repository root) does sections 1 to 4 on any Linux machine with conda and Singularity/Apptainer, a workstation as well as a SLURM cluster. The cloned repository is the project: put the inputs in their folders (or write their paths in `structural/config.yaml`), set the species code and options in `structural/config.yaml`, and run it with no options.

```bash
git clone https://github.com/danifilho/IWGC_annotation_v3.git MySp_v3 && cd MySp_v3
# inputs: structural/inputs/{genome,proteins,rnaseq,isoseq,softmasked}/   (see structural/inputs/README.md)
#         functional/databases/{current,herb_res_prots}/, functional/inputs/signalp_targetp/
# structural/config.yaml: species_abbreviation, helixer, add_utrs, ncrna, busco_lineage
./setup.sh --check          # only show what it finds
./setup.sh                  # show, ask, then download and write the configs
cd structural && ./run.sh   # local; on SLURM: ./submit_slurm.sh
cd ../functional && ./run.sh
```

**Where each input comes from** (first match): a `setup.sh` option → a path in `structural/config.yaml` (relative to `inputs/`, or absolute: then linked into its folder) → the file(s) in its folder. Folders that symlinked inputs point to are added to `extra_binds`.

| Input | Folder | Config key | Option | Found how |
|---|---|---|---|---|
| species code | | `species_abbreviation` | `--species` | required; setup.sh stops without it |
| genome | `inputs/genome/` | `fasta_file` | `--genome` | one FASTA; `.gz` is decompressed; a protein FASTA is refused |
| soft-masked genome | `inputs/softmasked/` | `softmasked_genome` | `--softmasked-genome` | one FASTA; EDTA is then skipped |
| proteins | `inputs/proteins/` | `protein_files` | `--proteins` | every FASTA; OrthoDB Viridiplantae is downloaded and added unless a `Viridiplantae*` file is there |
| Iso-Seq | `inputs/isoseq/` | `isoseq_reads` | `--isoseq` | one file (`.bam`, `.fa`, `.fq`, `.gz`) |
| RNA-seq | `inputs/rnaseq/` | `rnaseq_dir`, `rnaseq_r1/r2` | `--rnaseq-dir` | pairs `<lib>_R1`/`_R2` (also `.R1`, `_1`); the pattern is found |
| predictor | | `predictor` | `--predictor` | `""` = BRAKER4 with RNA-seq, else BRAKER3 |
| options | | `helixer`, `add_utrs`, `ncrna`, `ncrna_lncrna` | `--helixer`, `--no-helixer`, `--utrs`, `--ncrna`, `--lncrna`, ... | |
| IWGC databases | `functional/databases/` | | `--iwgc-db` | else the lab copy, if the machine has `Weed_lab/software/IWGC_functional_databases` |
| SignalP/TargetP | `functional/inputs/signalp_targetp/` | | `--signalp-targetp` | DTU downloads, built into `sigtarp.sif` |
| executor | | | `--executor` | SLURM when `sbatch` is on PATH; account = your SLURM default account; partition = the cluster's default |

Two inputs in one folder (e.g. two genome files), a missing species code or a missing genome stop setup.sh with a message saying what to put where. `--yes` does not ask (for scripts or a SLURM job). `--project DIR` puts the project in another folder (the module files are copied there, as before).

| Step | What `setup.sh` does |
|---|---|
| checks | Linux, conda, `singularity` or `apptainer`, git, wget/curl (and `sbatch` for SLURM) |
| environment | `conda env create -f environment.yml` (name `iwgc`, versions pinned); its own python is used, not a cluster module's |
| inputs | found and shown as above; asks before going on |
| module folders | `run.sh`, `run_settings.sh`; for SLURM also `profiles/slurm/config.yaml` and `submit_slurm.sh` |
| images | public images are pulled (table in section 2); EDTA, MultiLoc2 and SignalP/TargetP are built from the recipes in `*/containers/` |
| data | OrthoDB Viridiplantae (v12 by default), BUSCO lineage, Helixer `land_plant` model, Rfam (`ncrna`), UniRef50, Pfam-A, InterProScan 5.77-108.0 data; the two IWGC databases |
| BRAKER4 | clone (commit `6a5ee16`), its Snakemake 8.18.2 environment (installed without the cluster's `PYTHONPATH`) and a local or SLURM profile |
| config | both `config.yaml` (inputs, species, options, threads: local capped at the cores of the machine, SLURM per step) |
| check | dry run of both modules; list of anything still missing |

**Test on *A. palmeri* (2026-12-10, MSU HPCC):** a fresh clone with the genome given as an absolute path in `config.yaml`, the soft-masked genome, OrthoDB, Iso-Seq BAM and 21 RNA-seq pairs (symlinks) in the folders, and `helixer`, `add_utrs`, `ncrna` set in `config.yaml`. `setup.sh --yes --species AmaPa` (SLURM job) found all of them, linked the genome, added the three outside folders to `extra_binds`, took the IWGC databases from the lab copy, and the dry run planned BRAKER4 dual mode + Helixer + UTRs + ncRNA without EDTA (28 jobs). A second run read everything back from `config.yaml`. `git status` of the clone lists no input or output files.

- **Caches:** container caches and temporary files go to `<project>/tmp`, never to `$HOME`. conda itself still writes to `$HOME` (`~/.conda`, package cache): with a full home, set `CONDA_PKGS_DIRS` to another folder.
- **Re-running `setup.sh`:** it skips what is already there.
- **Reusing images and databases:** `--images-from DIR` symlinks existing images, and `--databases-from DIR` hard-links an existing `databases/` folder.

**Building images without root:**
- `setup.sh` runs `singularity build --fakeroot`. On Apptainer it retries with `--ignore-fakeroot-command`, which worked for all three recipes on MSU HPCC compute nodes (Apptainer 1.4.1, no `/etc/subuid` entry).
- The MultiLoc2 recipe installs nothing with `apt`, because `apt`/`dpkg` fail in such builds.
- If no build works on your machine, build the image elsewhere and copy it into `images/`.
- Lab copies of the three built images: `Weed_lab/software/IWGC_images/` (README + md5sums; `sigtarp.sif` is for lab use only, because of the DTU licence). Use them with `--images-from /mnt/ufs18/rs-028/Weed_lab/software/IWGC_images`.

## 1. Software

| Software | Version used | Notes |
|---|---|---|
| Snakemake | 9.13.7 | conda env (`iwgc`); also needs `biopython` 1.86 and `pandas` 2.3.3 |
| SingularityCE / Apptainer | SingularityCE 4.1.2 (Apptainer 1.4.1 also used for pulls) | |
| SLURM | — | optional: `run.sh` runs everything on one machine; with `EXECUTOR=slurm` (`--executor slurm`) every step is its own SLURM job |
| Python | 3.13 (host) | only the standard library is used by the host-side scripts |

```bash
conda env create -f environment.yml      # Snakemake 9.13.7 + SLURM executor plugin, biopython, pandas, pyyaml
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
| `gffread.sif` | `singularity pull gffread.sif docker://quay.io/biocontainers/gffread:0.12.7--h077b44d_6` | gffread 0.12.7 |
| `busco.sif` | `singularity pull busco.sif docker://ezlabgva/busco:v5.8.2_cv1` | BUSCO 5.8.2 |
| `busco_v6.1.0.sif` (`*_odb12` lineages, set `busco_image`) | `singularity pull busco_v6.1.0.sif docker://ezlabgva/busco:v6.1.0_cv2` | BUSCO 6.1.0 |
| `EDTA.sif` (masking) | `singularity build --fakeroot EDTA.sif structural/containers/EDTA_1.9.6.def` (lab copy: `Weed_lab/projects/Run_EDTA/images/EDTA_1.9.6.sif`) | EDTA 1.9.6 (`quay.io/biocontainers/edta:1.9.6` + GNU grep/sed/gawk/findutils; the plain biocontainers image has busybox grep and fails) |
| `bedtools.sif` (masking) | `singularity pull bedtools.sif docker://quay.io/biocontainers/bedtools:2.31.1--h13024bc_3` | bedtools 2.31.1 |

**ncRNA** (optional, `ncrna: true`; the BRAKER4 `run_ncrna` images):

| File in `images/` | Pull command | Notes |
|---|---|---|
| `trnascan-se.sif` | `singularity pull trnascan-se.sif docker://quay.io/biocontainers/trnascan-se:2.0.12--pl5321h031d066_0` | tRNAscan-SE 2.0.12 |
| `pybarrnap.sif` | `singularity pull pybarrnap.sif docker://quay.io/biocontainers/pybarrnap:0.5.1--pyhdfd78af_0` | pybarrnap 0.5.1 |
| `infernal.sif` | `singularity pull infernal.sif docker://quay.io/biocontainers/infernal:1.1.5--pl5321h031d066_2` | Infernal 1.1.5 (cmscan, cmpress) |
| `feelnc.sif` (`ncrna_lncrna`) | `singularity pull feelnc.sif docker://quay.io/biocontainers/feelnc:0.2--pl526_0` | FEELnc 0.2 |
| `stringtie.sif` (`ncrna_lncrna`, Iso-Seq) | `singularity pull stringtie.sif docker://quay.io/biocontainers/stringtie:3.0.3--h29c0135_0` | StringTie 3.0.3 |

Rfam (in `rfam_dir`): `Rfam.cm.gz`, `Rfam.clanin` and `database_files/family.txt.gz` from `https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/`, gunzipped, then `singularity exec images/infernal.sif cmpress -F rfam/Rfam.cm`. `setup.sh --ncrna` does all of this.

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

The images used to be on the Sylabs Cloud library (`library://danifilho/functional_annotation_images`). **That service no longer exists** (`library.sylabs.io` does not resolve, 2026-12-04), so they are now public images of the same versions, or built from recipes in `functional/containers/`.

| File in `images/` | Source | Tools inside |
|---|---|---|
| `agat.sif` | `docker://quay.io/biocontainers/agat:1.4.0--pl5321hdfd78af_0` | AGAT 1.4.0 (longest isoform only) |
| `gffread.sif` | `docker://quay.io/biocontainers/gffread:0.12.7--h077b44d_6` | gffread 0.12.7 |
| `mmseqs2.sif` | `docker://quay.io/biocontainers/mmseqs2:13.45111--h95f258a_1` | MMseqs2 13-45111. The earlier image was commit `ad5837b` (July 2021, 67 commits after release 13); on 500 *A. palmeri* proteins against the herbicide-resistance set both gave the same 647 hits |
| `iprscan.sif` | `docker://interpro/interproscan:5.77-108.0` | InterProScan 5.77-108.0 (same image as before) |
| `hmmer3.sif` | `docker://quay.io/biocontainers/hmmer:3.3--he1b5a44_0` | HMMER 3.3 |
| `samtools.sif` | `docker://quay.io/biocontainers/samtools:1.19.2--h50ea8bc_1` | samtools 1.19.2 |
| `multiloc2_v3.img` | build `functional/containers/multiloc2.def` | MultiLoc2 (NDHall/MultiLoc2-1 `noweb_nointerpro`, commit `9e03855`), Python 2.7.18, LIBSVM 3.24, BLAST+ 2.9.0; same predictions as the earlier image on 20 of 20 test proteins |
| `sigtarp.sif` | build `functional/containers/sigtarp.def` from your own SignalP 5.0b and TargetP 2.0 downloads | SignalP 5.0b, TargetP 2.0 (DTU licence: not redistributable; free for academic use at https://services.healthtech.dtu.dk/) |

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
├── run.sh, run_settings.sh             ├── run.sh, run_settings.sh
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
cp IWGC_annotation_v3/common/run.sh structural/ && cp IWGC_annotation_v3/common/run.sh functional/
# then: pull images into */images, place inputs, edit both config.yaml files (or let setup.sh do all of this)
```

---

