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

**Functional (vs. IWGC_Funcional)**
- **Database fix:** `GenomesDatabase.v1.prot` had glued FASTA headers that merged 49,542 proteins into one 18.9 M aa record, the best hit of 58 % of *P. minor* genes. The repaired FASTA is now required (`fix_fasta_headers.py`), and the `mmseqs2` rule refuses a FASTA with glued headers.
- **Named NCBI hits:** `best_hits` reports the best NCBI hit that has a product name (`ncbi_prefer_named_hits`), so 96 % of *P. minor* proteins get a name instead of 36 %.
- **Bug fix:** the parallel MMseqs2 searches shared `/tmp` and raced on MMseqs' `latest` symlink, which **silently dropped the NCBI search**. Each database now has its own tmp directory.
- **New rule `order_tsv`:** the TSV is written in assembly order, taken from the input GFF3 (AGAT sorts sequence names alphabetically, so its order cannot be used), and gets five position columns: `Gene ID`, `Chromosome`, `Start`, `End`, `Strand`. An alphabetical copy is kept.
- **New rule `functional_gff`** (`iwgc_functional_gff.py`): writes the functional GFF3 in the **IWGC release layout**, the same layout as the IWGC v1 files such as `SalTr_v01.0.gff` (GeneIDs from NCBI gene2refseq via `make_geneid_map.sh`). It replaces the earlier AGAT step (`agat_sp_manage_functional_annotation.pl`), which only accepts hits whose FASTA header has the UniProt `PE=` tag and wrote `product=hypothetical protein` for **every** gene. This affected the MAKER v2 functional GFF as well; see [TROUBLESHOOTING #27](Troubleshooting#27-agat-functional-gff-every-gene-is-hypothetical-protein).
- The duplicate `configfile:` line was removed, and `egrep \>` became `grep '^>'` (it raised a Python `SyntaxWarning`).


