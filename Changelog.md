# Changelog: what changed from v2


**Structural (vs. MAKER v2 and vs. a naive BRAKER setup)**
- MAKER is replaced by **BRAKER3 in ETP mode**, with Iso-Seq **reads** aligned by minimap2 `splice:hq`, as BRAKER requires for long reads.
- **One genome-wide training run** instead of per-chromosome runs (AUGUSTUS accuracy 0.75 vs 0.21–0.42).
- Protein DB = close relative **+ OrthoDB Viridiplantae**, with every file listed explicitly in the config.
- A new IWGC-ID GFF3 writer (`finalize_gff3.py`) that handles BRAKER's mixed AUGUSTUS/GeneMark GTF and computes CDS phases.
- A built-in GeneMark file-count cleanup, BAI→CSI fallback for large chromosomes, and a BUSCO guard against giant proteins.
- Gene models whose BRAKER protein has an internal stop codon (a few GeneMark.hmm3 predictions) are dropped before ID numbering (`drop_internal_stop_models`).
- **EDTA replaces RepeatModeler/RepeatMasker** for masking (`edta` → bedtools `softmask`), with the lab's EDTA 1.9.6 command; `te_annotation_gff` reuses an EDTA run.
- **BRAKER4** as a second predictor (`predictor: braker4`): proteins + trimmed Illumina RNA-seq, run as BRAKER4's own Snakemake workflow on SLURM; `braker4_results` reuses a finished run. With `isoseq_reads` also set, BRAKER4 runs in dual mode (Illumina + Iso-Seq). BRAKER4's Snakemake is run with `--scheduler greedy`.
- **Pre-processing script** `pre_processing_IWGC.py` for Illumina RNA-seq trimming (FastQC → fastp → FastQC → MultiQC).
- **Phase fix in `finalize_gff3.py`:** GeneMark models that start mid-codon keep their 5′ frame (before, the first CDS phase was always 0 and those few models were translated in the wrong frame).
- **Optional Helixer genes** (`helixer: true`): Helixer runs on the unmasked genome (GPU if the node has one, else CPU), TSEBRA scores its models with BRAKER's hints, and only supported Helixer genes at loci with no BRAKER gene are added, labelled `Helixer` in column 2. `helixer_gff` reuses a Helixer run.
- **Optional UTRs** (`add_utrs: true`): 5′/3′ UTRs from BRAKER's `braker_utr.gtf` (artefacts removed), else from the Helixer model with the identical CDS; each UTR line has its source in column 2. CDS and proteins are unchanged.
- `finalize_gff3.py`: a stop codon (or part of one) after an intron is kept as its own CDS segment instead of being dropped.
- **Optional ncRNA genes** (`ncrna: true`, `setup.sh --ncrna`): the tools of BRAKER4's `run_ncrna` (tRNAscan-SE, pybarrnap, Infernal/Rfam; FEELnc lncRNAs with `ncrna_lncrna`) run as steps of the Snakefile, and `add_ncrna.py` writes a second GFF3, `<SP>.v3.with_ncRNA.gff3`, with ncRNA genes (`AmaPaChr01An000010`). `<SP>.v3.gff3` does not change.

**Portability (any Linux machine or SLURM cluster)**
- **`setup.sh`** prepares a project: conda environment (`environment.yml`), module folders, inputs, images, public databases, BRAKER4, both `config.yaml`, then a dry run ([Installation and setup](Installation-and-Setup#0-quick-start-setupsh)).
- **`run.sh`** (from `common/`) replaces `run_structural.sb`, `run_structural_braker4.sb` and `run_functional.sb`: local (all cores) or SLURM (`EXECUTOR=slurm`, generated `profiles/slurm` and `submit_slurm.sh`). No fixed conda path, partition or account.
- **Images:** the Sylabs Cloud library no longer exists, so the functional images are public images of the same versions (MMseqs2 13-45111 for the earlier commit `ad5837b`, same hits on a test set). EDTA, MultiLoc2 and SignalP/TargetP are built from recipes in `*/containers/` (SignalP/TargetP from the user's DTU downloads).
- **`setup.sh` finds the inputs** (2026-12-10): the cloned repository is the project; inputs go in `structural/inputs/{genome,proteins,rnaseq,isoseq,softmasked}/` or as paths in `structural/config.yaml`, and the species code and options come from `config.yaml`. setup.sh shows what it found and asks (`--check`, `--yes`); options still override. It also uses the conda environment's own python, installs BRAKER4 without the cluster's `PYTHONPATH`, and no longer caps SLURM step threads at the CPUs of the machine running it.
- Functional thread counts are config keys (`mmseqs_threads`, `interproscan_threads`, `hmmer_threads`, `multiloc_jobs`), capped by Snakemake at the available cores.
- Tested on 2026-12-04 from a fresh folder, local executor, 32 cores: setup 11 min, structural 3 h, functional 2.5 h on *A. palmeri* Chr17A (15 Mb).

**Functional (vs. IWGC_Funcional)**
- **Database fix:** `GenomesDatabase.v1.prot` had glued FASTA headers that merged 49,542 proteins into one 18.9 M aa record, the best hit of 58 % of *P. minor* genes. The repaired FASTA is now required (`fix_fasta_headers.py`), and the `mmseqs2` rule refuses a FASTA with glued headers.
- **Named NCBI hits:** `best_hits` reports the best NCBI hit that has a product name (`ncbi_prefer_named_hits`), so 96 % of *P. minor* proteins get a name instead of 36 %.
- **Bug fix:** the parallel MMseqs2 searches shared `/tmp` and raced on MMseqs' `latest` symlink, which **silently dropped the NCBI search**. Each database now has its own tmp directory.
- **New rule `order_tsv`:** the TSV is written in assembly order, taken from the input GFF3 (AGAT sorts sequence names alphabetically, so its order cannot be used), and gets five position columns: `Gene ID`, `Chromosome`, `Start`, `End`, `Strand`. An alphabetical copy is kept.
- **New rule `functional_gff`** (`iwgc_functional_gff.py`): writes the functional GFF3 in the **IWGC release layout**, the same layout as the IWGC v1 files such as `SalTr_v01.0.gff` (GeneIDs from NCBI gene2refseq via `make_geneid_map.sh`). It replaces the earlier AGAT step (`agat_sp_manage_functional_annotation.pl`), which only accepts hits whose FASTA header has the UniProt `PE=` tag and wrote `product=hypothetical protein` for **every** gene. This affected the MAKER v2 functional GFF as well; see [TROUBLESHOOTING #27](Troubleshooting#27-agat-functional-gff-every-gene-is-hypothetical-protein).
- `functional_gff` keeps `Helixer` in column 2 for Helixer genes and UTRs; every other line gets `gff_source`.
- **NCBI GeneIDs are automatic** (rule `ncbi_geneid`, `scripts/geneid_map.py`, replaces the manual `make_geneid_map.sh` and `ncbi_geneid_map`): NCBI `gene2refseq` is streamed and filtered to the best hits; a protein whose version is no longer in it takes the GeneID of another version of the same accession, then that of an older IWGC functional GFF3 (`ncbi_geneid_previous_gffs`). *A. palmeri*: 24,018 genes with a GeneID instead of 18,926 (v1: 20,960).
- The functional GFF3 keeps column 2 of the structural GFF3 (`BRAKER4`, `Helixer`) by default; `gff_source` (e.g. `IWGC_v3`) relabels all but the Helixer lines.
- Run scripts set `XDG_CACHE_HOME=$WD/tmp/cache`: Snakemake wrote its source cache to `~/.cache` and failed when `$HOME` was over quota.
- The duplicate `configfile:` line was removed, and `egrep \>` became `grep '^>'` (it raised a Python `SyntaxWarning`).


