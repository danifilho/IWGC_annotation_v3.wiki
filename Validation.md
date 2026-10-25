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

### Independent BLAST (NCBI nr)

Remote `blastp` (BLAST+ 2.14.1) of the spot-check proteins against NCBI **nr, restricted to Viridiplantae**, e-value ≤ 1e-10, top 5 hits. The NCBI remote queue took 5–8 h per protein. These 5 proteins come from the first spot check, which ran before the database repair; their GFF3 annotation is unchanged in the final version.

| Gene | Functional GFF3 `Note` (best named hit, identity) | Top nr hits (identity) | Agreement |
|---|---|---|---|
| PhaMiChr04Cg125180 | myricetin 3-O-rhamnoside 1,2-glucosyltransferase UGT709G2-like [*Triticum dicoccoides*] (72.8 %) | unnamed protein [*Melica nutans*] (82.9 %); **myricetin 3-O-rhamnoside 1,2-glucosyltransferase UGT709G2** [*Aegilops tauschii*] (73.2 %); 7-deoxyloganetic acid glucosyl transferase-like [*Hordeum vulgare*] (72.7 %) | same protein name and family (UDP-glycosyltransferase) |
| PhaMiChr01Cg001060 | disease resistance protein Pik-2-like [*T. dicoccoides*] (83.2 %); InterPro: virus X resistance protein-like, coiled-coil domain | unnamed / hypothetical proteins [*T. durum*, *T. aestivum*] (81.4 %); **disease resistance protein RGA5-like** [*Triticum urartu*] (83.6 %) | same class (coiled-coil NLR resistance protein); different homolog names, as usual in this family |
| PhaMiChr05Bg392020 | ethylene-responsive transcription factor ERF094 [*Aegilops tauschii*]; InterPro: ethylene-responsive transcription factor | hypothetical / uncharacterized proteins of *Festuca glaucescens* and *Lolium* (82.6–85.5 %) | no contradiction; the closest nr hits have no name. The family is supported by InterPro (IPR044808) |
| PhaMiChr05Bg375680 | uncharacterized protein LOC119333627 [*T. dicoccoides*] (79.1 %); InterPro: AlgH-like | hypothetical / uncharacterized proteins of *Festuca glaucescens*, *Lolium rigidum*, *L. perenne* (86.5–87.5 %, full length) | consistent: uncharacterized in nr too |
| PhaMiChr05Bg391970 | ras-related protein RABA1f-like [*T. dicoccoides*] (97.2 %) | *(rerunning: the remote search returned no result after 8 h)* | |

In nr, too, the raw best hit is often an **unnamed** protein ("unnamed protein product"). The pipeline's named-hit rule avoids exactly this ([Functional pipeline §3](Functional-Pipeline#3-mmseqs2--best_hits-homology)).

Summary so far:
- **2/4 completed proteins confirm the name or family.** The UGT709G2 glucosyltransferase has the same name; the disease resistance protein is the same NLR class.
- **2/4 are consistent but not confirmable by name,** because their closest nr hits (*Festuca*, *Lolium*) are themselves unnamed.
- **No contradiction** between the functional GFF3 and nr.
