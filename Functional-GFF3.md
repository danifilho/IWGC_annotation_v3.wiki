# Functional GFF3: how it is built and what every field means

The functional GFF3 (`functional_outputs/<SP>.functional.gff3`) is the **release file** of an IWGC annotation. It contains the full structural annotation, with the functional information on each **gene** line. Its layout is the same as the IWGC v1 releases (e.g. `SalTr_v01.0.gff`).

It is written by the last rule of the functional Snakefile, `functional_gff`, which runs [`functional/scripts/iwgc_functional_gff.py`](https://github.com/danifilho/IWGC_annotation_v3/blob/main/functional/scripts/iwgc_functional_gff.py).

---

## Contents
1. [Example](#1-example)
2. [How it is built](#2-how-it-is-built)
3. [Header lines](#3-header-lines)
4. [The 9 columns](#4-the-9-columns)
5. [Column 9 on gene lines](#5-column-9-on-gene-lines)
6. [Column 9 on all other lines](#6-column-9-on-all-other-lines)
7. [What is only in the TSV](#7-what-is-only-in-the-tsv)
8. [Differences from the IWGC v1 files](#8-differences-from-the-iwgc-v1-files)
9. [Numbers for *Phalaris minor*](#9-numbers-for-phalaris-minor)
10. [How to check a functional GFF3](#10-how-to-check-a-functional-gff3)

---

## 1. Example

```
##gff-version 3
##Generated using iwgc_functional_gff.py, PhaMi_v3, 2026-10-22 16:00:37
##Project Name : PhaMi
##Job Name  : IWGC Annotation Pipeline
##Tool      : InterProScan 5.77-108.0, MultiLoc2, MMseqs2
Chr01C  IWGC_v3  gene  1482104  1484206  .  -  .  ID=PhaMiChr01Cg000020;Name=PhaMiChr01Cg000020;Dbxref=XP_003577295.1:100842279:802.0;Ontology_term=GO:0005507%2CGO:0016491;Note=laccase-15 [Brachypodium distachyon]:(InterPro|IPR045087|Multicopper oxidase)
Chr01C  IWGC_v3  mRNA  1482104  1484206  .  -  .  ID=PhaMiChr01Cg000020-mRNA-1;Parent=PhaMiChr01Cg000020
Chr01C  IWGC_v3  exon  1483965  1484206  .  -  .  ID=PhaMiChr01Cg000020-mRNA-1:1;Parent=PhaMiChr01Cg000020-mRNA-1
Chr01C  IWGC_v3  exon  1483643  1483881  .  -  .  ID=PhaMiChr01Cg000020-mRNA-1:2;Parent=PhaMiChr01Cg000020-mRNA-1
...
Chr01C  IWGC_v3  CDS   1483965  1484206  .  -  0  ID=PhaMiChr01Cg000020-mRNA-1:cds;Parent=PhaMiChr01Cg000020-mRNA-1
Chr01C  IWGC_v3  CDS   1483643  1483881  .  -  1  ID=PhaMiChr01Cg000020-mRNA-1:cds;Parent=PhaMiChr01Cg000020-mRNA-1
...
```
(Columns are tab-separated in the real file.)

---

## 2. How it is built

```
structural GFF3 ──► AGAT: longest isoform per gene ──► gffread -J: proteins of complete models
                                                            │
      ┌─────────────────────────────────────────────────────┤
      ▼                     ▼                    ▼          ▼
 MMseqs2 vs NCBI       InterProScan          HMMER/Pfam   SignalP, TargetP,
 (+ UniRef50, herbres) (IPR, GO, members)                 MultiLoc2
      └──────────────┬──────┴────────────────────┴──────────┘
                     ▼
          functional_merge.py → one row per annotated mRNA
                     ▼
          order_tsv → assembly order + Gene ID / Chromosome / Start / End / Strand
                     ▼
          functional_annotation.tsv ──┐
 InterProScan raw TSV ────────────────┼──► iwgc_functional_gff.py ──► <SP>.functional.gff3
 structural GFF3 (all features) ──────┤
 NCBI protein→GeneID map (optional) ──┘
```

**Step by step:**

1. **Proteins.** AGAT keeps the longest isoform of each gene. `gffread -J` extracts its protein and drops incomplete models (no start or stop codon, or an internal stop). *P. minor* v3 gives 44,960 proteins from 44,965 genes.
2. **Searches**, for every protein:
   - **MMseqs2** (`easy-search`, iterative sensitivity up to `-s 7`) against three databases. For the NCBI database the reported hit is the best **named** hit with e-value < 1e-5 (see [NCBI best hit](#ncbi-best-hit-rules) below). For the other two it is the best hit.
   - **InterProScan** 5.77-108.0 (`--goterms --pathways --iprlookup`): InterPro entries, GO terms and member-database signatures (Pfam, PANTHER, Gene3D, …).
   - **HMMER** (Pfam-A), **SignalP 5**, **TargetP 2**, **MultiLoc2**.
3. **TSV.** `functional_merge.py` merges all results into one row per mRNA. `order_tsv` sorts the rows into assembly order and adds the position of each mRNA.
4. **GFF3.** `iwgc_functional_gff.py` reads:
   - the **structural GFF3**, with all genes, isoforms and features (and UTRs and tRNAs for MAKER);
   - **`functional_annotation.tsv`**, which provides the NCBI hit, description, bitscore and GO terms;
   - the **raw InterProScan TSV**, which provides the InterPro entry for `Note`;
   - optionally, the **protein → GeneID map**, for `Dbxref`.

   It then makes two passes over the structural GFF3:
   - **Pass 1** finds, for each gene, the mRNA that was annotated, i.e. the one present in the TSV.
   - **Pass 2** writes every feature in the original order. It sets column 2, writes the functional attributes on gene lines, and keeps only `ID` and `Parent` on all other lines.

### NCBI best hit rules
- The search uses the **repaired** `GenomesDatabase.v1.fixed.prot` (see [Troubleshooting #28](Troubleshooting#28-most-ncbi-best-hits-are-the-same-id-aa049522-ra)).
- Only hits with **e-value < 1e-5** are considered, ranked by bitscore.
- With `ncbi_prefer_named_hits: true` (the default), the hit reported is the best one whose FASTA header has a **description**. The database holds 49,542 proteins with bare `AA…-RA` headers: an oat proteome added from CoGe for IWGC v1, with no name and no species. They are used only when no named hit passes the cut.

---

## 3. Header lines

| Line | Content |
|---|---|
| `##gff-version 3` | GFF3 specification |
| `##Generated using iwgc_functional_gff.py, <SP>_<version>, <date time>` | script, species code + `annotation_version`, generation time |
| `##Project Name : <SP>` | species code (`species_name`) |
| `##Job Name  : IWGC Annotation Pipeline` | fixed text, as in v1 |
| `##Tool      : <tools>` | from `functional_tools` in `config.yaml` |

---

## 4. The 9 columns

| # | Name | Content in the functional GFF3 |
|---|---|---|
| 1 | **seqid** | chromosome or scaffold (`Chr01C`, …), copied from the structural GFF3 |
| 2 | **source** | kept from the structural GFF3: `BRAKER4` / `BRAKER3`, or `Helixer` for genes added from Helixer and UTRs taken from Helixer. With `gff_source` set (e.g. `IWGC_v3`, like `IWGC_v1` in the v1 files), that label replaces every source except `Helixer` |
| 3 | **type** | `gene`, `mRNA`, `exon`, `CDS`. MAKER-based annotations also have `five_prime_UTR`, `three_prime_UTR` and `tRNA` |
| 4 | **start** | 1-based start, copied from the structural GFF3 |
| 5 | **end** | 1-based end, inclusive, copied |
| 6 | **score** | copied from the structural GFF3 (`.` for BRAKER3 annotations) |
| 7 | **strand** | `+` or `-` |
| 8 | **phase** | `0`, `1` or `2` on `CDS` lines (bases to skip to reach the first full codon of that segment); `.` elsewhere |
| 9 | **attributes** | see sections 5 and 6 |

Coordinates, strands and phases are never changed: the structural annotation inside the functional GFF3 is identical to the structural GFF3.

---

## 5. Column 9 on gene lines

```
ID=PhaMiChr01Cg000020;Name=PhaMiChr01Cg000020;Dbxref=XP_003577295.1:100842279:802.0;Ontology_term=GO:0005507%2CGO:0016491;Note=laccase-15 [Brachypodium distachyon]:(InterPro|IPR045087|Multicopper oxidase)
```

Attributes always appear in this order: `ID`, `Name`, `Dbxref`, `Ontology_term`, `Note`.

### `ID` and `Name`
The gene ID from the structural annotation, written twice. The IWGC scheme is `<SP><seqid>g<NNNNNN>`, with the counter increasing by 10 along the genome.

### `Dbxref` — NCBI best hit
Format: **`<protein accession>:<GeneID>:<bitscore>`**

| Part | Source | Example |
|---|---|---|
| protein accession | the NCBI best hit (see [NCBI best hit rules](#ncbi-best-hit-rules)), from the TSV column `NCBI Subject; E-value; Bit score` | `XP_003577295.1` |
| GeneID | NCBI Gene ID of that protein, from the `ncbi_geneid` rule (`scripts/geneid_map.py`): NCBI `gene2refseq` for the same accession.version, else another version of the same accession (RefSeq replaced the protein since the database was made), else the GeneID of the same accession in an older IWGC functional GFF3 (`ncbi_geneid_previous_gffs`). Otherwise the number of a `LOC<number>` in the description (that number *is* the GeneID), else `NA` | `100842279` |
| bitscore | MMseqs2 bitscore of the hit, with one decimal | `802.0` |

- `Dbxref` is **omitted** when the protein has no NCBI hit.
- The GeneID is `NA` for unnamed `AA…` hits (not NCBI records) and for accession versions that NCBI has retired (e.g. `.1` after the record moved to `.2`).

### `Ontology_term` — GO terms
- All GO terms that InterProScan assigned to the protein (from InterPro entries and from PANTHER), without duplicates, taken from the TSV column `IPRSCAN GO`.
- They are joined with `%2C`, the encoded comma (GFF3 reserves `,` for multiple values).
- The attribute is **omitted** when there are no GO terms.

### `Note` — description
Format: **`<NCBI description>:(<database>|<accession>|<name>)`**

| Part | Source |
|---|---|
| NCBI description | the description of the NCBI best hit, i.e. its FASTA header without the accession. It includes the species in brackets, e.g. `laccase-15 [Brachypodium distachyon]` |
| `(<database>\|<accession>\|<name>)` | the protein's InterProScan match with the **lowest e-value**. An **InterPro entry** is preferred: `(InterPro\|IPR045087\|Multicopper oxidase)`. If the protein has no InterPro entry, the best member-database signature is used instead, e.g. `(PANTHER\|PTHR37178\|…)`, `(MobiDBLite\|mobidb-lite\|consensus disorder prediction)`. Matches without an e-value (such as MobiDBLite) rank last |

Special cases:
| Situation | `Note` |
|---|---|
| no NCBI hit with e-value < 1e-5 | `Unknown Protein` |
| gene not annotated at all: tRNA genes, models dropped by `gffread -J` | `Unknown Protein` |
| NCBI hit without a description (an unnamed `AA…` hit used as fallback) | `Unknown Protein:(InterPro\|…)` |
| NCBI hit but no InterProScan match | the description only, without `:(...)` |

### Character encoding
GFF3 reserves some characters inside attribute values. They are percent-encoded:

| Character | Encoded |
|---|---|
| `;` | `%3B` |
| `=` | `%3D` |
| `&` | `%26` |
| `,` | `%2C` |
| `%` | `%25` |

Example: `tricetin 3'%2C4'%2C5'-O-trimethyltransferase` is `tricetin 3',4',5'-O-trimethyltransferase`.

---

## 6. Column 9 on all other lines

`mRNA`, `exon`, `CDS`, UTR and `tRNA` lines keep **only `ID` and `Parent`**:

```
ID=PhaMiChr01Cg000020-mRNA-1;Parent=PhaMiChr01Cg000020
ID=PhaMiChr01Cg000020-mRNA-1:1;Parent=PhaMiChr01Cg000020-mRNA-1
ID=PhaMiChr01Cg000020-mRNA-1:cds;Parent=PhaMiChr01Cg000020-mRNA-1
```
All CDS segments of one mRNA share the same ID (`<mRNA>:cds`), as allowed by GFF3 for a multi-line feature.

Other attributes of the structural GFF3, such as `Name` on mRNAs and `braker_id=`, are dropped here, as in v1. They are still in the structural GFF3.

All isoforms of a gene are kept. The functional annotation on the gene line comes from the **longest** isoform, which is the one that was annotated.

---

## 7. What is only in the TSV

To stay compatible with the IWGC v1 layout, the GFF3 carries only the NCBI hit, the GO terms and the main InterProScan match. Everything else is in `functional_annotation.tsv`, one row per annotated mRNA:

| TSV column | Content |
|---|---|
| `ID sequence` | annotated mRNA (longest isoform) |
| `Gene ID`, `Chromosome`, `Start`, `End`, `Strand` | position of that mRNA, from the structural GFF3 |
| `NCBI DESCRIPTION` | description of the NCBI best hit (same as in `Note`) |
| `NCBI Subject; E-value; Bit score` | NCBI best hit |
| `herbres Subject; E-value; Bit score` | best hit in the herbicide-resistance KO set |
| `uniref Subject; E-value; Bit score` | best UniRef50 cluster |
| `SignalP Pos; Pr` | signal peptide cleavage site and probability |
| `TargetP Prediction; noTP; SP; mTP; cTP; luTP; CS Position` | targeting prediction and probabilities |
| `MULTILOC` | MultiLoc2 subcellular localization |
| `IPRSCAN GO` | GO terms with their source |
| `IPRSCAN IPR` | all InterPro entries |
| `Hmmer Pfam` | Pfam domains from hmmscan |

---

## 8. Differences from the IWGC v1 files

| | IWGC v1 (`SalTr_v01.0.gff`) | This pipeline |
|---|---|---|
| Column 2 | `IWGC_v1` | source of the structural GFF3 (`BRAKER4`, `Helixer`), or `gff_source` |
| mRNA score | a number (meaning not documented) | copied from the structural GFF3 (`.` for BRAKER3) |
| Isoforms | one mRNA per gene (MAKER) | BRAKER3 may predict several; annotation comes from the longest |
| UTRs | yes (MAKER) | none with BRAKER3; kept when present (MAKER v2) |
| `Dbxref` middle field | NCBI GeneID, or `cogeFid…` for `AA` hits | NCBI GeneID (`gene2refseq`, other version, or the v1 GFF3), or `NA` |
| NCBI best hit | best hit; in the v1 database the `AA` proteins were merged into one record | best **named** hit, from the repaired database |

The original v1 pipeline ([PattersonWeedLab/IWGC_annotation_pipeline](https://github.com/PattersonWeedLab/IWGC_annotation_pipeline)) ran these steps in `Functional_Annotation_v4.sh`. The GFF3 itself was written by an unpublished Python package (`keyGene`, referenced in `pipeline_config.sh`), so this layout was reproduced from the v1 release files.

---

## 9. Numbers for *Phalaris minor*

| | v3 (BRAKER3) | v2 (MAKER) |
|---|---|---|
| Genes in the GFF3 | 44,965 | 57,163 (incl. 2,039 tRNA) |
| Proteins annotated (TSV rows) | 44,960 | 47,494 |
| Genes with `Dbxref` (NCBI hit) | 43,566 | 46,238 |
| … with a product name | 43,293 | 45,938 |
| … with a GeneID | 42,164 | 44,662 |
| Genes with `Ontology_term` | 31,545 | 33,046 |
| `Note` with an InterProScan match | 42,707 | 45,608 |
| `Note=Unknown Protein` (no NCBI hit) | 1,399 | 10,925 |

Most frequent species of the NCBI best hits (v3): *Triticum dicoccoides* 20,077, *Aegilops tauschii* 11,339, *Brachypodium distachyon* 8,664.

### *Amaranthus palmeri* (AmaPa v3, BRAKER4 + Helixer + UTRs)

| | v3 | v1 (MAKER, `AmaPa_v01.0.gff`) |
|---|---|---|
| Genes in the GFF3 | 25,364 | 26,353 (incl. 1,480 tRNA) |
| Proteins annotated (TSV rows) | 25,356 | — |
| Genes with `Dbxref` (NCBI hit) | 24,486 | 20,996 |
| … with a GeneID | 24,018 | 20,960 |
| Genes with `Ontology_term` | 17,518 | 13,476 |
| `Note` with an InterProScan match | 22,137 | 18,565 |
| `Note=Unknown Protein` | 880 | 5,357 |

Most frequent species of the NCBI best hits: *Beta vulgaris* 9,168, *Chenopodium quinoa* 7,439, *Spinacia oleracea* 4,902. GeneIDs: 13,153 best-hit accessions found as such in the current `gene2refseq`, 4,093 through another version of the same accession, 1,287 through `AmaPa_v01.0.gff`; 692 accessions (468 genes) have none. With the exact accession only, 18,926 genes had a GeneID: about a quarter of the database proteins have been replaced by a new version in RefSeq since the database was made. Details: [Figuring out: A. palmeri, test 14](Figuring-Out-Amaranthus-BRAKER4).

---

## 10. How to check a functional GFF3

```bash
G=functional_outputs/PhaMi.functional.gff3
# features per type
grep -v '^#' $G | cut -f3 | sort | uniq -c
# genes without an NCBI hit (should be a minority, plus tRNA genes)
grep -P '\tgene\t' $G | grep -c 'Note=Unknown Protein'
# no single NCBI subject should dominate
grep -P '\tgene\t' $G | grep -o 'Dbxref=[^:]*' | sort | uniq -c | sort -rn | head -3
# structure unchanged: same coordinates as the structural GFF3
diff <(grep -v '^#' inputs/PhaMi.v3.gff3 | cut -f1,3-8) <(grep -v '^#' $G | cut -f1,3-8) && echo identical
```

A validation on 300 random genes is described in [Validation](Validation#validation-of-the-functional-gff3-against-swiss-prot-300-random-genes). It re-extracts the proteins from the genome using only the GFF3, compares every field with the raw MMseqs2 and InterProScan outputs, and compares the names with UniProtKB/Swiss-Prot.
