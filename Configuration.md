# Configuration reference

Every key of the two `config.yaml` files. Paths are relative to `volume_name` unless they start with `/`. Templates: [structural/config.yaml](https://github.com/danifilho/IWGC_annotation_v3/blob/main/structural/config.yaml), [functional/config.yaml](https://github.com/danifilho/IWGC_annotation_v3/blob/main/functional/config.yaml).

### `structural/config.yaml`

| Key | Meaning | *P. minor* value |
|---|---|---|
| `volume_name` | absolute path of the structural workdir | `/mnt/gs21/scratch/.../structural` |
| `species_abbreviation` | IWGC code, used as the gene-ID prefix | `PhaMi` |
| `predictor` | `braker3` (proteins + Iso-Seq) or `braker4` (proteins + trimmed Illumina RNA-seq) | `braker3` |
| `extra_binds` | extra host directories bound into every container (e.g. targets of symlinks in `inputs/`) | `[]` |
| `fasta_file` | unmasked genome in `inputs/` | `phalaris_swapped.fasta` |
| `te_annotation_gff` | optional EDTA `*.mod.EDTA.TEanno.gff3` of this genome in `inputs/`: skips EDTA, only bedtools runs | `""` |
| `softmasked_genome` | optional already soft-masked genome in `inputs/`: skips all masking | the EDTA + RepeatMasker soft-masked genome |
| `edta_species` | EDTA `--species`: `others`, `Rice` or `Maize` | `others` |
| `edta_cds` | optional CDS FASTA (species or close relative) in `inputs/`, EDTA `--cds` | `""` |
| `edta_sensitive` | EDTA `--sensitive` (1 adds RepeatModeler, 3–5× slower) | 0 |
| `edta_extra` | other EDTA options | `""` |
| `edta_threads` | EDTA threads | 8 |
| `protein_files` | list of protein FASTA files in `inputs/` | Lolium + Viridiplantae |
| `isoseq_reads` | FLNC/HiFi reads in `inputs/` (`.bam`, `.fa[.gz]`, `.fq[.gz]`); `""` = proteins only. With `braker4` + RNA-seq: BRAKER4 dual mode | `PhaMi.flnc.bam` |
| `rnaseq_dir` | `braker4`: directory of the **trimmed** Illumina pairs ([Pre-processing](Pre-processing)); absolute path allowed | — |
| `rnaseq_r1`, `rnaseq_r2` | file names of R1/R2, `{lib}` = library | `{lib}_R1.fq.gz`, `{lib}_R2.fq.gz` |
| `rnaseq_libraries` | library names; empty = every file matching `rnaseq_r1` | `[]` |
| `minimap2_threads` / `minimap2_index_batch` | alignment threads / `-I` (must exceed the genome size) | 32 / `16G` |
| `braker_threads` | BRAKER threads (**≤ 48**); for `braker4`, CPUs per BRAKER4 SLURM job | 48 |
| `braker_species` | name of the new AUGUSTUS model (`braker3`) | `PhaMi_v3` |
| `drop_internal_stop_models` | drop models whose BRAKER protein has an internal stop codon (before ID numbering) | `true` |
| `braker4_dir` | clone of [Gaius-Augustus/BRAKER4](https://github.com/Gaius-Augustus/BRAKER4) | — |
| `braker4_env` | script that puts BRAKER4's Snakemake 8.18 + `snakemake-executor-plugin-slurm` first on `PATH` | — |
| `braker4_profile` | BRAKER4 SLURM workflow profile (account, partition, binds) | — |
| `braker4_jobs` | BRAKER4 jobs at the same time | 2 |
| `braker4_extra_args` | extra arguments for BRAKER4's Snakemake | `--set-resources hisat2_align:mem_mb=32000` |
| `braker4_config` | overrides of BRAKER4's `config.ini`, by section (e.g. `SLURM_ARGS: {mem_of_node: 180000, max_runtime: 10080}`, `containers: {braker3_image: ...}`) | — |
| `braker4_results` | a finished BRAKER4 `output/<sample>/results` to reuse instead of running BRAKER4 | `""` |
| `helixer` | `true`: add Helixer genes at loci where BRAKER has no gene, TSEBRA-filtered ([4b](Structural-Pipeline#4b-optional-helixer-genes-helixer--braker_hints--helixer_merge)) | `false` |
| `helixer_gff` | a Helixer GFF3 already made, in `inputs/`: Helixer is not run | `""` |
| `helixer_image` | Helixer image (`gglyptodon/helixer-docker:helixer_v0.3.7_cuda_12.2.2-cudnn8_1`) | `images/helixer.sif` |
| `helixer_lineage` | `land_plant`, `vertebrate`, `invertebrate` or `fungi` | `land_plant` |
| `helixer_model_dir` | models from `fetch_helixer_models.py` (absolute; add to `extra_binds` if outside `volume_name`); `""` = Helixer downloads them (needs internet) | — |
| `helixer_gpu` | ask SLURM for a GPU (`helixer_partition`, `gres: gpu:1`); `false` = CPU node. Same predictions either way | `true` |
| `helixer_partition` | SLURM partition of the GPU job | `general-long-gpu` |
| `helixer_threads` / `helixer_mem_mb` | Helixer CPUs / memory (TensorFlow uses ~8 cores on CPU) | 8 / 64000 |
| `helixer_extra_args` | other `Helixer.py` options | `""` |
| `helixer_intron_support` | fraction of a Helixer model's introns that BRAKER's hints must support (TSEBRA `intron_support`; BRAKER uses 1.0) | 0.5 |
| `add_utrs` | `true`: add 5′/3′ UTRs, BRAKER's first, else Helixer's on an identical CDS, labelled by source in column 2 ([5b](Structural-Pipeline#5b-optional-utrs-add_utrs)) | `false` |
| `ncrna` | `true`: also write `<SP>.v3.with_ncRNA.gff3` = the final GFF3 + ncRNA genes from tRNAscan-SE, pybarrnap and Infernal/Rfam (BRAKER4 `run_ncrna` tools); `<SP>.v3.gff3` is unchanged ([5c](Structural-Pipeline#5c-optional-ncrna-genes-ncrna_)) | `false` |
| `rfam_dir` | folder with `Rfam.cm` (cmpress-indexed), `Rfam.clanin`, `family.txt` (setup.sh downloads them) | `rfam` |
| `ncrna_threads` | threads of tRNAscan-SE, pybarrnap, FEELnc | 16 |
| `ncrna_cmscan_chunks` | cmscan: the genome is split into this many files of about equal size, scanned as parallel jobs | 10 |
| `ncrna_cmscan_threads` | threads per cmscan job (cmscan memory grows with threads) | 8 |
| `ncrna_max_coding_overlap` | an ncRNA with more than this fraction of its length on coding exons is dropped (BRAKER4: 0.5) | 0.5 |
| `ncrna_lncrna` | `true`: + FEELnc lncRNAs (filter, codpot shuffle mode, classifier) | `false` |
| `ncrna_transcripts` | transcript GTF in `inputs/` for FEELnc; `""` = StringTie `-L` on the Iso-Seq alignment | `""` |
| `busco_lineage` | local lineage directory | `busco_downloads/lineages/poales_odb10` |
| `busco_image` | BUSCO image; `*_odb12` lineages need BUSCO 6 | `images/busco.sif` |
| `busco_max_protein_length` | longer proteins are excluded from BUSCO | 10000 |
| `busco_threads` | BUSCO threads | 16 |

### `functional/config.yaml`

| Key | Meaning |
|---|---|
| `volume_name` | absolute path of the functional workdir |
| `fasta_file` | genome in `inputs/` |
| `final_filtering_gff` | structural GFF3 in `inputs/` (`<SP>.v3.gff3`) |
| `species_name` | output prefix |
| `mmseqs_databases` | list of `{name, path}`; the `ncbi` entry is required and also needs `ncbidata` (FASTA with descriptions) |
| `multiloc_script` | `ml2_one_by_one.sh` (do not change) |
| `ncbi_prefer_named_hits` | report the best NCBI hit **with a description** (default `true`); the database contains 49,542 unnamed oat proteins that would otherwise be the best hit of most grass genes |
| `annotation_version` | release tag of the functional GFF3 header (`v3`) |
| `gff_source` | `""` (default): column 2 is kept from the structural GFF3 (`BRAKER4`/`BRAKER3`, `Helixer`). A label such as `IWGC_v3` replaces it on every line except the `Helixer` ones |
| `functional_tools` | text of the `##Tool` header line |
| `mmseqs_threads`, `interproscan_threads`, `hmmer_threads`, `multiloc_jobs` | threads per step (20, 30, 4, 20); Snakemake caps them at the cores it has |
| `ncbi_geneid` | `true` (default): rule `ncbi_geneid` fills the GeneID field of `Dbxref` automatically from NCBI `gene2refseq` (streamed; the node needs internet). `false`: LOC number of the description, else `NA` |
| `ncbi_gene2refseq` | URL of `gene2refseq.gz` (default NCBI FTP), or a local copy for nodes without internet |
| `ncbi_geneid_previous_gffs` | older IWGC functional GFF3 files of the species (e.g. the v1 release): their `Dbxref` GeneIDs are used for best hits whose protein NCBI has since replaced and removed |


