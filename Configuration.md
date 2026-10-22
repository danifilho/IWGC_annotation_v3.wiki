# Configuration reference

Every key of the two `config.yaml` files. Paths are relative to `volume_name` unless they start with `/`. Templates: [structural/config.yaml](https://github.com/danifilho/IWGC_annotation_v3/blob/main/structural/config.yaml), [functional/config.yaml](https://github.com/danifilho/IWGC_annotation_v3/blob/main/functional/config.yaml).

### `structural/config.yaml`

| Key | Meaning | *P. minor* value |
|---|---|---|
| `volume_name` | absolute path of the structural workdir | `/mnt/gs21/scratch/.../structural` |
| `species_abbreviation` | IWGC code, used as the gene-ID prefix | `PhaMi` |
| `fasta_file` | unmasked genome in `inputs/` | `phalaris_swapped.fasta` |
| `softmasked_genome` | optional pre-masked genome in `inputs/`; `""` = run masking | `""` |
| `protein_files` | list of protein FASTA files in `inputs/` | Lolium + Viridiplantae |
| `isoseq_reads` | FLNC/HiFi reads in `inputs/` (`.bam`, `.fa[.gz]`, `.fq[.gz]`); `""` = proteins only | `PhaMi.flnc.bam` |
| `repeatmodeler_threads`, `repeatmasker_threads` | masking threads | 64 |
| `minimap2_threads` / `minimap2_index_batch` | alignment threads / `-I` (must exceed the genome size) | 32 / `16G` |
| `braker_threads` | BRAKER threads (**≤ 48**) | 48 |
| `braker_species` | name of the new AUGUSTUS model | `PhaMi_v3` |
| `drop_internal_stop_models` | drop models whose BRAKER protein has an internal stop codon (before ID numbering) | `true` |
| `busco_lineage` | local lineage directory | `busco_downloads/lineages/poales_odb10` |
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
| `annotation_version`, `gff_source` | release tag and column-2 source of the functional GFF3 (`v3`, `IWGC_v3`) |
| `functional_tools` | text of the `##Tool` header line |
| `ncbi_geneid_map` | optional `protein<TAB>GeneID` table for the `Dbxref` GeneID field (e.g. from NCBI `gene2refseq`) |


