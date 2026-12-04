# Figuring out

This section is a lab notebook. It is where we put **work in progress**: tests, comparisons, dead ends and decisions that are not part of the finished pipeline yet. Pages here can be messy and can change every day. When something here is settled, it moves to the regular pages (Setup, Pipelines, Troubleshooting).

Each entry says what we tried, why, the exact commands, where the files are, and what happened.

## Open topics

| Topic | Started | Status |
|---|---|---|
| [*Amaranthus palmeri*: BRAKER4](Figuring-Out-Amaranthus-BRAKER4) | 2026-10-23 | 13 tests. **Final AmaPa v3 in `Weed_lab/Amaranthus/AmaPa_v3_final/`**: Run 2 (Iso-Seq) + UTRs + 671 Helixer genes, 25,364 genes, BUSCO 98.8 %, 73.8 % of mRNAs with both UTRs. Functional annotation done (test 14): 96.6 % of proteins named, functional GFF3 in the v1 layout. Next: STAR |
| [*Alopecurus myosuroides* (blackgrass)](Figuring-Out-Alopecurus) | 2026-12-02 | BASF and BAYER assemblies annotated separately (BRAKER4 dual + Helixer + UTRs). RNA-seq trimmed; both runs submitted |
| [Helixer](Figuring-Out-Helixer) | 2026-11-05 | 4 tests. Runs on CPU too (identical models, ~2.3× slower than a V100S). TSEBRA adds 392–671 supported Helixer genes to AmaPa Run 2 (+1–2 BUSCOs). Optional `helixer: true` branch in the Snakefile: end-to-end test passed (25,364 genes, BUSCO 98.8 %). `add_utrs`: BRAKER + Helixer UTRs labelled by source in column 2 (73.8 % of mRNAs with both UTRs). On `main` (`444231e`) |

## Closed topics

_None yet._
