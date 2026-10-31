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

### Validation of the functional GFF3 against Swiss-Prot (300 random genes)

**Question:** does the functional GFF3 match (1) what the pipeline computed and (2) the biology?

This test **replaces** an earlier check that used 5 genes and a remote BLAST against NCBI nr (see [Why the earlier check was replaced](#why-the-earlier-check-was-replaced)).

Everything is in `/mnt/gs21/scratch/dasilvaf/iwgc_pipeline_v3/validation_swissprot/`. One SLURM job (`run_validation.sb`, 16 CPUs) did all the work in **53 s**.

#### Sample

A stratified random sample of the **44,965 genes**, with a fixed seed (`random.Random(42)`, `scripts/sample_genes.py`). The stratum comes from the gene `Note`:

| Stratum | Genes in the GFF3 | Sampled |
|---|---|---|
| **named**: a real protein name | 33,379 | 200 |
| **hypothetical**: the name contains *hypothetical / uncharacterized / unnamed / predicted protein / unknown* | 9,914 | 50 |
| **unknown**: `Note=Unknown Protein` | 1,672 | 50 |

The 1,672 "Unknown Protein" genes are 1,399 with no NCBI hit, plus 273 whose only NCBI hit is an unnamed `AA…-RA` entry. These keep `Dbxref`, see [Functional GFF3](Functional-GFF3).

Each gene is tested on its annotated mRNA, the one in `functional_annotation.tsv`.

#### Part 1: technical consistency (`scripts/check_consistency.py`)

For every sampled gene:

| Check | How | Result |
|---|---|---|
| Protein | rebuilt **from the genome using only the functional GFF3** (`gffread -y`) == protein that was annotated (`PhaMi.aa`) | **300/300** |
| `Dbxref` vs TSV | subject and bitscore == TSV `NCBI Subject` | **300/300** |
| `Dbxref` vs MMseqs2 | subject and bitscore == raw `PhaMi_ncbi_best_hit.out` (named-hit rule) | **300/300** |
| `Note` vs TSV | description == TSV `NCBI DESCRIPTION` | **300/300** |
| `Ontology_term` vs TSV | GO set == TSV `IPRSCAN GO` | **300/300** |
| InterPro in `Note` | the IPR shown is among the protein's InterProScan IPRs | **300/300** |

**300/300 on all six checks: 0 errors (95 % CI for the error rate: 0–1.3 %).** The GFF3 exactly reflects the pipeline results.

#### Part 2: biological check against Swiss-Prot

- Database: **UniProtKB/Swiss-Prot release 2026_03** (02-Sep-2026). It is **manually curated**, so every entry has a real name.
- Search: **DIAMOND 2.2.8** (`quay.io/biocontainers/diamond:2.2.8--he361c42_0`) `blastp --more-sensitive -e 1e-5 -k 5`.
- The Swiss-Prot best hit is an **independent** reference. The pipeline itself never uses Swiss-Prot.

Classification (`scripts/compare_swissprot.py`, then `scripts/manual_review.py`):
- **not testable**: no hit, or a weak hit (identity < 30 % or query coverage < 50 %, which means only a domain or a distant homolog).
- **same protein**: same name after removing `-like`, `isoform X…`, `putative/probable`, organelle suffixes, or an accepted synonym (e.g. PCNA = DNA sliding clamp PCNA, PEX7 = PTS2 receptor, S27a = eS31).
- **same family**: same family, different member or paralog number (e.g. receptor-like protein 3 vs 2, bHLH94 vs bHLH96, ABCG6 vs ABCG16).
- **different**: different function.

The automatic first pass was **reviewed by hand**, including every non-exact match and the "same" matches made by substring (2 of these were paralog numbers, e.g. dirigent protein 22 vs 2, and were moved to "same family"). Every decision is in [`validation/swissprot_comparison.reviewed.tsv`](https://raw.githubusercontent.com/wiki/danifilho/IWGC_annotation_v3/validation/swissprot_comparison.reviewed.tsv) (per-gene technical checks: [`validation/consistency.tsv`](https://raw.githubusercontent.com/wiki/danifilho/IWGC_annotation_v3/validation/consistency.tsv)), with a note for each override.

**Named genes (n = 200):**

| Result | Genes | % of testable (95 % CI) |
|---|---|---|
| same protein | 141 | **84.9 %** (78.7–89.6 %) |
| same family | 25 | 15.1 % |
| **different** | **0** | **0 %** (0–2.3 %) |
| not testable (11 no hit, 23 weak hit) | 34 | – |

**So, of the 166 named genes that could be tested, 100 % agree with Swiss-Prot at least at the family level, 85 % with the same protein name, and none disagree.**
- The 25 "same family" are almost all paralog numbers. The pipeline takes the name of the closest grass homolog in NCBI, and Swiss-Prot has the curated paralog, often from *Arabidopsis* or rice. At the family level this is expected.
- Among the 23 weak hits, 12 still have the same name, 8 the same family, and 3 are unclear. One of the unclear ones is "mucin-5AC-like": an animal-protein name on a plant protein, most likely from low-complexity sequence.

**Hypothetical genes (n = 50):**
- 38 have no Swiss-Prot hit and 6 only a weak one. That is consistent with "uncharacterized".
- 2 hit Swiss-Prot entries that are themselves "Uncharacterized protein At4g15970" and "Uncharacterized ATP-dependent helicase C29A10.10c". Consistent.
- **4 (8 %, 95 % CI 3–19 %) have a strong, named Swiss-Prot hit:**
  - GCN5-related N-acetyltransferase 10 (58 % identity, 69 % coverage);
  - BIIDXI-like protein At5g11420 (45 %, 98 %);
  - BTB/POZ domain protein At1g30440 (61 %, 99 %);
  - GL2-INTERACTING REPRESSOR 1 (52 %, 75 %).

  These are **missed names, not wrong names.** The ranked NCBI hits of these 4 genes (MMseqs2, top 15, descriptions from `GenomesDatabase.v1.fixed.prot`) show **two different causes**:

  | Gene | Swiss-Prot name | Named hit in NCBI? | Cause |
  |---|---|---|---|
  | PhaMiChr06Bg396540 | BTB/POZ At1g30440 | yes, **rank 3** (90.7 % vs 90.8 % for the "uncharacterized" hit at rank 2) | named-hit rule |
  | PhaMiChr07Bg433920 | GL2-INTERACTING REPRESSOR 1 | yes, but only at rank 15 (137 vs 188 bits) | named-hit rule |
  | PhaMiChr02Cg051060 | GCN5-related N-acetyltransferase 10 | **no**: all top 15 are "uncharacterized" | no named grass homolog in NCBI |
  | PhaMiChr01Bg223190 | BIIDXI-like At5g11420 | **no**: all top 15 are "uncharacterized" | no named grass homolog in NCBI |

  **Possible improvements:**
  1. Also treat `uncharacterized / hypothetical / PREDICTED: uncharacterized` hits as unnamed in the named-hit rule (today it only skips the `AA…-RA` entries). That fixes the first kind of case.
  2. When NCBI only has "uncharacterized" hits, take the name from UniRef50 or Swiss-Prot. That fixes the second kind.

  **Is change 1 standard practice? Not uniformly** (checked in each tool's docs or source, 2026-10-24):

  | Tool | Hits named "hypothetical / uncharacterized" | Source |
  |---|---|---|
  | AHRD (plant protein naming) | **rejected**: description-line blacklist (`^uncharacterized`, `^hypothetical`, `^unknown`, `^predicted protein`, …); configurable | [README](https://github.com/asishallab/AHRD-1), [blacklist_descline.txt](https://raw.githubusercontent.com/asishallab/AHRD-1/master/test/resources/blacklist_descline.txt) |
  | EnTAP | **down-weighted**, not removed: "uninformative" alignments are scored lower; configurable list | [execution flags](https://entap.readthedocs.io/en/latest/Running_EnTAP/execution_flags.html) |
  | funannotate | **not filtered**: top Swiss-Prot hit (≥ 60 % identity and coverage); "uncharacterized protein" treated as a valid NCBI name | [annotate.py](https://raw.githubusercontent.com/nextgenusfs/funannotate/master/funannotate/annotate.py) |
  | PANNZER2 | weighted consensus of many neighbours; no such filter described | [Törönen et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6031051/) |
  | Blast2GO / OmicsBox, MAKER | not found / not verified | – |

  Also note: skipping the `AA…-RA` hits is **our own v3 addition**, not an IWGC standard. The v2 `best_hits` rule took the top hit with no filter. It fixes **missing data**: those 49,542 oat proteins entered the database from CoGe with no description at all. "Uncharacterized protein" is different: it is NCBI's real name for a protein of unknown function. Skipping it can transfer a name from a much more distant homolog (PhaMiChr07Bg433920: the named hit is at rank 15, 137 vs 188 bits). If change 1 is made, the safer form is EnTAP-like: take the named hit only when it is nearly as good as the top hit (e.g. ≥ 90 % of its bitscore, a threshold we would choose, not a published one). Another option is to use AHRD itself.

  With only 4 cases, the share of the 9,914 "uncharacterized" genes that could get a name is uncertain (8 %, 95 % CI 3–19 %, for both causes together; about half of that for change 1 alone). Applying change 1 to all genes and counting would give the real number.

**Unknown genes (n = 50):** 0 Swiss-Prot hits. Consistent: these proteins have no known homolog.

#### Conclusion

- **Technical:** the functional GFF3 reproduces the pipeline outputs exactly (300/300 genes, 6 checks each).
- **Biological:** no named gene contradicts the curated Swiss-Prot reference (0/166, upper bound 2.3 %). 85 % have the same protein name and the rest the same family.
- **Weak point:** ~8 % of the "uncharacterized" genes could get a real name (see above). These are missed names, not wrong ones. About half come from the named-hit rule, and half from having no named grass homolog in NCBI.

#### Why the earlier check was replaced

The first independent check (October 2026) blasted 5 spot-check proteins remotely against NCBI nr (Viridiplantae, top 5 hits). It was replaced because:
- **5 genes is too few.** Even 5/5 would only say the error rate is below ~50 %.
- **The 5 were easy cases** (RefSeq hit + InterPro).
- **Top-5 nr hits are mostly unnamed proteins** of recently sequenced grasses (*Festuca*, *Lolium*), so the test often could not confirm a name. It reached 2 confirmed and 2 "consistent but not confirmable" out of the 4 that finished.
- **The NCBI remote queue took 5–8 h per protein.** The 5th (PhaMiChr05Bg391970, a Rab GTPase) first returned an empty result after 8 h, and its rerun was cancelled by the cluster, so the check was closed at 4/5.

None of the 4 completed proteins contradicted the GFF3. The earlier 5-gene spot check of technical consistency (5/5 identical) is now covered by Part 1 (300 genes).
