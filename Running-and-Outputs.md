# Running and outputs

## Running

### Structural

```bash
cd structural_workdir
snakemake -n                       # dry run: check the job list
sbatch run_structural.sb           # or run directly:
# snakemake --cores 64 --use-singularity --singularity-args "-B $PWD" --rerun-triggers mtime --keep-going --rerun-incomplete -p
```

Check early that BRAKER runs in the expected mode:
```bash
grep "will be executed in" braker_outputs/braker.log
# Both protein and RNA-Seq data in input detected. BRAKER will be executed in ETP mode (BRAKER3).
```

### Functional

```bash
cp structural_workdir/final_outputs/PhaMi.v3.gff3 functional_workdir/inputs/
ln structural_workdir/inputs/<genome>.fasta functional_workdir/inputs/     # hard link
cd functional_workdir
snakemake -n
sbatch run_functional.sb
```

After each run, check for failed rules (`--keep-going` does not stop on errors):
```bash
grep -n "Error in rule" *.err
```


### Reruns: avoid redoing BRAKER
Always keep `--rerun-triggers mtime`, as the `run_*.sb` wrappers do. Without it, a small code or config change makes Snakemake rerun BRAKER (hours). To redo only some steps, force them explicitly, e.g. `-R finalize_gff3` or `-R functional_gff`. See [Troubleshooting #26](Troubleshooting#26-snakemake-reruns-braker-after-a-small-edit).

## Outputs

### Structural (`structural_workdir/`)

| Path | Content |
|---|---|
| `final_outputs/<SP>.v3.gff3` | **final annotation** (gene / mRNA / exon / CDS; IWGC IDs) |
| `final_outputs/<SP>.v3.proteins.fa`, `<SP>.v3.cds.fa` | all isoforms, same IDs as the GFF3 |
| `final_outputs/<SP>.v3.longest.proteins.fa` | one protein per gene |
| `final_outputs/<SP>.v3.stats.txt` | gene-set statistics and sanity checks |
| `final_outputs/<SP>.v3.excluded_internal_stop.txt` | BRAKER transcripts dropped for internal stop codons |
| `busco_outputs/<SP>.v3.busco_summary.txt` | BUSCO summary (+ `busco_<SP>.tar.gz`) |
| `braker_outputs/` | full BRAKER run (`braker.gtf`, `braker.log`, hints, GeneMark-ETP, AUGUSTUS) |
| `braker_inputs/augustus_config/species/<braker_species>` | **trained AUGUSTUS model** (reusable) |
| `braker_inputs/isoseq.minimap2.bam`, `isoseq.flagstat.txt` | Iso-Seq alignment |
| `masking_outputs/`, `repeat_modeler_outputs/`, `repeat_masker_outputs/` | soft-masked genome, repeat library, repeat GFF |

Gene IDs follow the IWGC scheme, with the counter increasing by 10 across the genome in FASTA order:

```
PhaMiChr01Cg000010                  gene
PhaMiChr01Cg000010-mRNA-1           mRNA   (braker_id=g4474.t1)
PhaMiChr01Cg000010-mRNA-1:1         exon
PhaMiChr01Cg000010-mRNA-1:cds       CDS
```

### Functional (`functional_workdir/functional_outputs/`)

| Path | Content |
|---|---|
| `functional_annotation.tsv` | **one row per protein, in assembly order** (see the columns below) |
| `functional_annotation.alphabetical.tsv` | same content, alphabetical order |
| `<SP>.functional.gff3` | **IWGC-format functional GFF3** (see below) |

The functional GFF3 has the structural annotation plus `Dbxref`, `Ontology_term` and `Note` on each gene line. **Every field is explained on the [Functional GFF3](Functional-GFF3) page.**

TSV columns:
- `ID sequence` (the annotated mRNA = longest isoform)
- `Gene ID`, `Chromosome`, `Start`, `End`, `Strand`: position of that mRNA, taken from the structural GFF3 (1-based, inclusive)
- `NCBI DESCRIPTION`, `NCBI Subject;E-value;Bit`
- `herbres Subject;E-value;Bit`, `uniref Subject;E-value;Bit`
- `SignalP Pos;Pr`, `TargetP ...`, `MULTILOC`
- `IPRSCAN GO`, `IPRSCAN IPR`, `Hmmer Pfam`

Intermediate outputs of every step are listed in [Functional pipeline](Functional-Pipeline) and [Structural pipeline](Structural-Pipeline).


