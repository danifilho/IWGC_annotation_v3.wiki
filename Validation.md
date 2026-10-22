# Validation

How the pipeline and its outputs were tested on *Phalaris minor* (2026-10).

## Structural pipeline

| Test | Result |
|---|---|
| Every step at full scale (4.9 Gb genome) | ran as standalone SLURM jobs and produced the released v3 annotation: 44,965 genes, BUSCO C:95.9 % |
| `structural/Snakefile` end to end, single chromosome (Chr07B, 216 Mb, all 4.1 M Iso-Seq reads) | 10/10 rules, no errors, 3 h on 48 CPUs. BRAKER3 in ETP mode, AUGUSTUS accuracy 0.71. 13 models with internal stops dropped, 0 left. Gene IDs contiguous (5,027 genes, `PhaMiChr07Bg000010`…`g050270`) |
| GFF3 writer (`finalize_gff3.py`) | 0 warnings on the full genome. Proteins re-extracted with gffread from the GFF3: 1 internal stop, 3 not starting with M and 6 CDS not a multiple of 3, out of 49,216 (before the internal-stop filter existed) |

The test runs exposed bugs, all fixed and documented in [Troubleshooting](Troubleshooting): #25 internal stops, #26 rerun triggers, and the stats counting sequence lines instead of proteins.

## Functional pipeline

| Test | Result |
|---|---|
| `functional/Snakefile` on the full v3 proteome (44,960 proteins) | completed, incl. the rules `order_tsv`, `functional_gff`, `ncbi_unnamed_subjects` and the named-hit `best_hits` |
| NCBI database | the original FASTA merged 49,542 proteins into one record. After the repair, 5,989,485 records and 0 hits to the merged record (see [Troubleshooting #28](Troubleshooting#28-most-ncbi-best-hits-are-the-same-id-aa049522-ra)) |
| Structure inside the functional GFF3 | columns 1 and 3–8 identical to the structural GFF3 (`diff` on every line) |
| TSV positions | every row has Gene ID, Chromosome, Start, End and Strand, equal to the mRNA line of the structural GFF3 |

### Spot check of the functional GFF3 (5 random genes)

`spotcheck.sh` (fixed random seed) picks 5 genes with an NCBI RefSeq hit and an InterPro entry. For each gene it:
1. re-extracts the protein **from the genome using only the functional GFF3** (gffread) and compares it with the protein that was annotated;
2. compares `Dbxref`, `Note` and `Ontology_term` with the TSV, the raw MMseqs2 best hit and the raw InterProScan output.

Result on the final v3 GFF3: **5/5 proteins identical**, and every field matches its source. The genes were PhaMiChr02Cg048480 (interferon-related developmental regulator), PhaMiChr05Cg147240 (DUF547 protein), PhaMiChr05Cg153610 (NAC domain protein), PhaMiChr01Cg000550 (receptor-like protein EIX2) and PhaMiChr05Cg153650 (MuDR transposase). Their MMseqs2 alignments cover 83–100 % of the protein, at 69–93 % identity.

### Independent BLAST
A remote `blastp` against NCBI nr of the 5 spot-check proteins is used as an independent check of the names. *(Result pending.)*
