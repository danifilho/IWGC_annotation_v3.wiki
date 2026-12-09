# Running and outputs

## Running

### Structural

Each module folder (made by `setup.sh`, see [Installation and setup](Installation-and-Setup#0-quick-start-setupsh)) has `run.sh`. It activates the conda environment, keeps temporary files and caches in `tmp/`, binds `volume_name` + `extra_binds` into the containers, and runs Snakemake with `--rerun-triggers mtime --keep-going --rerun-incomplete`. Extra options go to Snakemake.

```bash
cd structural_workdir
./run.sh -n                        # dry run: check the job list
./run.sh                           # this machine (CORES in run_settings.sh, default: all)
./submit_slurm.sh                  # SLURM (EXECUTOR=slurm): small orchestrator job, every step is its own job
```

- **Executor:** `run_settings.sh` holds the choice (`EXECUTOR=local|slurm`, `CORES`, `CONDA_ENV`, `CONDA_BASE`). The SLURM account, partition and memory per step are in `profiles/slurm/config.yaml`.
- **BRAKER4:** with `predictor: braker4`, trim the RNA-seq first ([Pre-processing](Pre-processing)). BRAKER4 then runs as its own workflow with `braker4_profile`, which is local or SLURM like the rest.
```bash
tail logs/braker4.log              # BRAKER4's Snakemake progress (x of N steps)
```

Check early that BRAKER3 runs in the expected mode:
```bash
grep "will be executed in" braker_outputs/braker.log
# Both protein and RNA-Seq data in input detected. BRAKER will be executed in ETP mode (BRAKER3).
```

### Functional

```bash
cd functional_workdir
./run.sh -n
./run.sh                           # or ./submit_slurm.sh
```
`run.sh` takes `../structural/final_outputs/<SP>.v3.gff3` and the genome of `../structural/inputs/` by itself when they are not in `inputs/` yet (hard link, else copy).

After each run, check for failed rules (`--keep-going` does not stop on errors):
```bash
grep -n "Error in rule" .snakemake/log/*.log *.err 2>/dev/null
```


### Reruns: avoid redoing BRAKER
Always keep `--rerun-triggers mtime`, as `run.sh` does. Without it, a small code or config change makes Snakemake rerun BRAKER (hours). To redo only some steps, force them explicitly, e.g. `-R finalize_gff3` or `-R functional_gff`. See [Troubleshooting #26](Troubleshooting#26-snakemake-reruns-braker-after-a-small-edit).

## Outputs

### Structural (`structural_workdir/`)

| Path | Content |
|---|---|
| `final_outputs/<SP>.v3.gff3` | **final annotation** (gene / mRNA / exon / CDS; IWGC IDs) |
| `final_outputs/<SP>.v3.proteins.fa`, `<SP>.v3.cds.fa` | all isoforms, same IDs as the GFF3 |
| `final_outputs/<SP>.v3.longest.proteins.fa` | one protein per gene |
| `final_outputs/<SP>.v3.stats.txt` | gene-set statistics and sanity checks |
| `final_outputs/<SP>.v3.with_ncRNA.gff3` (`ncrna: true`) | the final annotation + ncRNA genes (`ncRNA_gene` → `tRNA` / `rRNA` / `snoRNA` / ... → `exon`) |
| `final_outputs/<SP>.v3.ncRNA_summary.tsv` (`ncrna: true`) | ncRNAs per tool and class: predicted, dropped (coding exons / other ncRNA), kept, genes |
| `ncrna_outputs/` (`ncrna: true`) | raw tRNAscan-SE (`tRNAscan.gff3`, `.txt`), pybarrnap, cmscan `infernal.tblout`; with `ncrna_lncrna`: `transcripts.gtf`, `lncRNA.gtf`, `feelnc_classifier.txt` |
| `final_outputs/<SP>.v3.excluded_internal_stop.txt` | BRAKER transcripts dropped for internal stop codons |
| `busco_outputs/<SP>.v3.busco_summary.txt` | BUSCO summary (+ `busco_<SP>.tar.gz`) |
| `braker_outputs/` | full BRAKER run (`braker.gtf`, `braker.log`, hints, GeneMark-ETP, AUGUSTUS) |
| `braker_inputs/augustus_config/species/<braker_species>` | **trained AUGUSTUS model** (reusable) |
| `braker_inputs/isoseq.minimap2.bam`, `isoseq.flagstat.txt` | Iso-Seq alignment |
| `edta_outputs/` | EDTA run: `*.mod.EDTA.TEanno.gff3` (TE annotation), `*.TElib.fa` (TE library), `*.TEanno.sum` |
| `masking_outputs/<genome>.softmask.fasta` | soft-masked genome |
| `braker4_run/` (`braker4`) | BRAKER4 workdir: `samples.csv`, `config.ini`, HISAT2 BAMs, `output/<SP>/results/` (incl. `braker_report.html`) |
| `braker_outputs/quality_control/` (`braker4`) | BRAKER4 QC: training summary, BUSCO/compleasm, gene-set plots |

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


