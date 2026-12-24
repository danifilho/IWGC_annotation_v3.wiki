# Figuring out: *Phalaris minor* and *Convolvulus arvensis* with BRAKER4

**Goal.** Both species lacked a GFF3 with UTRs and a functional GFF3 in the IWGC v1 layout:
- *P. minor* v3 (October 2026) was made with BRAKER3 + Iso-Seq: no UTRs.
- *C. arvensis* v2 was made with MAKER: it has MAKER UTRs, but no functional GFF3.

The annotations must be reproducible with the pipeline as it is on GitHub, so both species are re-annotated **from scratch** with it (structural + functional), not patched by hand.

## P1: Why not patch the existing annotations (2026-12-20)

Two shortcuts were started and dropped, because nobody could get the same files by running the pipeline:
- *P. minor*: UTRs from `stringtie2utr.py` (BRAKER4's script) on the GeneMark-ETP StringTie assembly of the October BRAKER3 run. In the pipeline, BRAKER3 + `add_utrs` only gives Helixer UTRs.
- The raw InterProScan TSVs of both species were no longer in scratch (the functional GFF3 needs them for the domain name in `Note`). A standalone InterProScan job for *C. arvensis* was submitted and cancelled.

## P2: BRAKER4 without Illumina (`e746791`)

BRAKER4 has an **IsoSeq mode** (Iso-Seq + proteins, no short reads), but the pipeline only ran BRAKER4 with Illumina RNA-seq, so Iso-Seq-only species fell back to BRAKER3. Changes:
- `structural/Snakefile`: `predictor: ""` = `braker4` with RNA-seq **or** Iso-Seq (or `braker4_results`), else `braker3`; BRAKER4 accepts Iso-Seq without RNA-seq; `--r1/--r2` are passed only when there are libraries.
- `structural/scripts/braker4_setup.py`: `--r1/--r2` optional; stops if there is neither RNA-seq nor Iso-Seq.
- `common/detect_inputs.py` (used by `setup.sh`): same default; shows `braker4 (IsoSeq mode: Iso-Seq + proteins)`.
- `config.yaml`, `setup.sh --help`, README: text.

With BRAKER4 the UTRs come from BRAKER4 (`braker_utr.gtf`), as for *A. palmeri*.

## P3: Set-up and runs (2026-12-20)

Each species is a fresh clone of the repository (`e746791`) set up by `setup.sh`, as anyone would do:

```bash
# P. minor: the existing EDTA soft-masked genome is reused (--softmasked-genome skips EDTA)
./setup.sh --yes --species PhaMi --genome <Weed_lab>/Phalaris_minor/genome/phalaris_swapped.fasta \
  --softmasked-genome <Weed_lab>/Phalaris_minor/genome/PhaMi.softmasked.fa \
  --proteins <Weed_lab>/Phalaris_minor/evidence/Lolium_rigidum_APGP_CSIRO_protein.fa \
  --isoseq <Weed_lab>/Phalaris_minor/evidence/isoseq_v3/PhaMi.flnc.bam \
  --helixer --utrs --busco-lineage embryophyta_odb12 --executor slurm --slurm-gpu-partition general-long-gpu \
  --images-from <Weed_lab>/software/IWGC_images --databases-from <AmaPa functional>/databases
# C. arvensis: EDTA from scratch (edta_threads 32)
./setup.sh --yes --species ConAr --genome <Weed_lab>/Convolvulus_arvensis/genome/ConAr_ref.fasta \
  --proteins <Weed_lab>/Convolvulus_arvensis/evidence/Convolvulus_Prots.fasta \
  --isoseq <Weed_lab>/Convolvulus_arvensis/evidence/Convolvulus_arvensis_Isoseq.bay.syn.cor.AR1850001.clustered.hq.fasta \
  --helixer --utrs --busco-lineage embryophyta_odb12 --executor slurm --slurm-gpu-partition general-long-gpu \
  --images-from <Weed_lab>/software/IWGC_images --databases-from <AmaPa functional>/databases
cd structural && ./submit_slurm.sh     # then functional/ after structural
```

| | *P. minor* | *C. arvensis* |
|---|---|---|
| Folder (scratch) | `IWGC_annotation/Phalaris_minor/v3_braker4/` | `IWGC_annotation/Convolvulus_arvensis/v3_braker4/` |
| Iso-Seq | 4.1 M FLNC reads | 440,121 clustered HQ transcripts (no FLNC reads available) |
| Proteins | *L. rigidum* + OrthoDB 12 Viridiplantae | Convolvulaceae (NCBI) + OrthoDB 12 Viridiplantae |
| Masking | existing EDTA soft-masked genome | EDTA |
| Structural job | 23371723 (see P4), then **23426674** (P5) | 23363057, then 23426690 (P5), then 23460176 (P7), then **23543745** (P8) |

Both dry runs passed. This is also the first run of the BRAKER4 IsoSeq mode through the pipeline.

**Planned names in Weed_lab:** `Convolvulus_arvensis/ConAr_v3/`; the October BRAKER3 *P. minor* v3 becomes `PhaMi_v3_braker3/` and the new one `PhaMi_v3/`.

## P4: Three set-up bugs found on the first runs (2026-12-20)

These runs are the first time `setup.sh` set up BRAKER4 on SLURM (the *A. palmeri* and blackgrass runs used a hand-written BRAKER4 profile). Fixed on `main`; both projects were updated with `git pull` and the same change:

| Problem | Cause | Fix |
|---|---|---|
| BRAKER4's Snakemake crashed on start (`No module named 'snakemake.io.flags'`) | `snakemake-executor-plugin-slurm-jobstep` 0.6.2 (new) needs a newer Snakemake than 8.18.2; `setup.sh` did not pin it | `ef0c425`: the BRAKER4 environment pins slurm-jobstep 0.6.1, interface-common 1.24.0, interface-executor-plugins 9.4.0 (the versions of the working *A. palmeri* environment) |
| BRAKER4 jobs got 2 CPUs instead of 48 | the generated BRAKER4 SLURM profile had no `cores:`, so Snakemake capped threads at the 2 CPUs of the orchestrator job | `2e8ded4`: `cores: <--cores>` in the profile |
| The resume stopped with `IncompleteFilesException` | a stopped BRAKER4 run leaves incomplete files | `9e6207f`: the `braker` rule runs BRAKER4 with `--rerun-incomplete` |

The *P. minor* run was restarted three times for these (orchestrators 23363058 → 23367734 → 23370556 → **23371723**); the Helixer job was restarted with it. One of the restarts was a submission from a shell that had BRAKER4's environment active, not a pipeline bug. The *C. arvensis* run (EDTA) did not need a restart.

## P5: Both runs ran out of memory (2026-12-21)

Both structural runs failed on 2026-12-21 with SLURM `OUT_OF_MEMORY`, about 20 h in.

| Run | Where | Cause | Fix |
|---|---|---|---|
| *P. minor* | BRAKER4 `normalize_cds` (step 22 of 35, after AUGUSTUS, TSEBRA and the compleasm selection) | BRAKER4 gives its one-thread rules `mem_of_node / cpus_per_task` = 180,000 / 48 = 3,750 MB. `normalize_cds` loads the whole 4.9 Gb genome in Python. `extract_final_sequences` and `get_longest_isoform`, still to come, load it too. The *A. palmeri* genome is small enough to fit. | `50bea99`: the `braker` rule adds `--set-resources` for these three rules with 4x the genome size (min 8 GB; 20 GB for *P. minor*), in the same flag as `braker4_extra_args` (user entries come after and win) |
| *C. arvensis* | EDTA, Helitron step (after LTR 8 h and TIR 6.5 h) | the SLURM profile from `setup.sh` gave EDTA a fixed 46 GB; HelitronScanner's memory grows with threads and this run used 32 (`edta_threads` raised from the default 8) | `50bea99` + `83b49ba`: EDTA's memory is `max(46 GB, 4 GB x edta_threads)` (128 GB here), set in the Snakefile, overridable with `edta_mem_mb`; the fixed value was removed from the profile |

`50bea99` also runs EDTA with `--overwrite 0` (new key `edta_overwrite`, default 0). EDTA then keeps each raw step whose output is non-empty, so the *C. arvensis* rerun reuses the LTR and TIR results (about 14 h) and redoes only the Helitron step, whose output from the failed attempt is empty.

Both projects were updated with `git pull` (the local `config.yaml` written by `setup.sh` was stashed and restored; the *C. arvensis* EDTA profile line was removed as the new `setup.sh` writes it). Dry runs: *P. minor* passes the three rules at 20,076 MB, *C. arvensis* EDTA at 128,000 MB. Resubmitted: *P. minor* **23426674** (BRAKER4 resumes at `normalize_cds`), *C. arvensis* **23426690**.

## P6: *P. minor* structural result (2026-12-21)

Job 23426674 finished in 2 h after the resume (BRAKER4 from `normalize_cds` to the end, then the Helixer merge, UTRs, BUSCO).

| | *P. minor* v3 (BRAKER4 IsoSeq + Helixer) |
|---|---|
| Genes / mRNAs | 49,564 / 54,090 (45,159 BRAKER4 genes; Helixer added 4,405 at new loci, dropped 3,064 alternatives at BRAKER loci) |
| UTRs | 71.0% of mRNAs have both; 5': 16,128 from BRAKER4 (Iso-Seq), 22,297 from Helixer; 3': 16,925 BRAKER4, 21,742 Helixer |
| Internal stops / excluded models | 0 / 0 |
| BUSCO proteins (embryophyta_odb12, n=2026) | C:96.3% [S:10.7%, D:85.6%], F:1.8%, M:1.9% (high D: B and C subgenomes) |
| AUGUSTUS after optimization | exon Sn 85.7% Sp 82.2% |

The October BRAKER3 v3 had 44,965 genes and no UTRs. Functional module submitted: **23432620** (pipeline defaults).

## P7: *C. arvensis* EDTA ran out of memory again (2026-12-22)

Job 23426690 failed after 10.5 h, at the same Helitron step, with 128 GB. The cause given in P5 was wrong: HelitronScanner itself finished. The memory goes to the next step, EDTA's `flanking_filter.pl`, which runs one `blastn` per thread (word size 7, no low-complexity filter) with the 60 bp around each candidate's ends.

Measured on the *C. arvensis* genome (1.25 Gb), one query each:

| Query | Hits | Time | Peak memory |
|---|---|---|---|
| ordinary flank | 23 | 4 s | 0.25 GB |
| flank ending in (TA)n | 2,846,902 | 96 s | 6.6 GB |

32 such searches at once need about 210 GB, plus the hits that the Perl script keeps in memory.

**Fix** (`a857689`, `ebdd844`): EDTA's memory is `edta_threads x (2 GB + 5.3 GB per Gb of genome)`, at least 46 GB; `edta_mem_mb` still overrides it. For *C. arvensis* on 32 threads: 286 GB. The 2 GB per thread for Perl is an estimate, not a measurement.

Resubmitted as **23460176**. LTR and TIR results are reused again; HelitronScanner (about 10 h) runs again because EDTA resumes only from finished steps.

## P8: *C. arvensis* EDTA done; the soft-masking step was stuck (2026-12-23)

**EDTA:** job 23460334 completed in 26 h with the memory from P7 (peak seen before the final annotation: 142 GB of 286 GB). TEs: 70.34% of the genome.

**Soft-masking:** the next rule, `softmask`, was still running after 6 h. `bedtools maskfasta` had finished in 5 min; the command after it, an `awk` `gsub` that only counts the masked bases for the log, was still running. Its time grows with the square of the line length, and this genome has long sequences on single lines (1 Mb took 1.5 s, 0.5 Mb 0.5 s).

**Fix** (`700bce7`): the bases are counted with `tr`. Whole genome in 20 s: 922,479,793 of 1,310,320,161 bp soft-masked (70.4%, as EDTA reports). The masked genome itself is not affected. Tested on a two-sequence toy genome in the rule's container.

The orchestrator was stopped and resubmitted as **23543745**; the dry run keeps the EDTA and Helixer results and starts at `softmask`.

***P. minor* functional:** InterProScan and MultiLoc2 done. TargetP is slow on the single CPU that the `sigtarp` rule gets: 20 models at about 1 h 26 min each.

## P9: BUSCO server down: BRAKER4 lost its BUSCO hints without an error (2026-12-23/24)

`busco-data.ezlab.org` stopped answering (also from the login node). BRAKER4 downloads its lineages from there during the run, and two steps of *C. arvensis* failed:

| Step | What happened |
|---|---|
| `busco_genome` | failed after 19 min of retries, so BRAKER4 stops after the running step (GeneMark-ETP) |
| `run_compleasm` | failed **without an error**: BRAKER4 ignores its exit code and continues with **0 hints** for AUGUSTUS. The only trace is a `[WARNING]` in `logs/<SP>/compleasm/compleasm.log` |

The other v3 runs are not affected. BUSCO hints: *A. palmeri* 15,916; blackgrass BASF 49,348 and BAYER 46,792; *P. minor* 29,616.

compleasm 0.2.8 also fails with the lineages already on disk. It is written to fall back to them, but it catches its own `URLError` class, not the one from `urllib`.

**Fix** (`1c378f5`):
- `setup.sh` downloads the compleasm lineages once, next to the BUSCO lineage, and BRAKER4 reads both from there (`paths.busco_download_path`).
- `setup.sh` makes a copy of `compleasm.py` that catches the network error (`except OSError`), mounted over the original in the BRAKER4 containers.
- The `braker` rule stops with an error if compleasm gave 0 hints, and a rerun repeats that step.

**Test** with the server down, on the first 15 Mb of the genome: BUSCO ran offline; compleasm failed without the corrected copy, and gave 845 hints with it (job 23561117). The new download step of `setup.sh` could not be tested while the server is down.

*C. arvensis* gets the lineages that the *P. minor* run had downloaded. Job 23563296 (`resume.sb`) starts when 23543745 ends, prepares the project as the new `setup.sh` does, and submits the structural module again.

## P10: *C. arvensis* TSEBRA out of memory (2026-12-24)

The resume (23563296 → structural job 23567122) worked: compleasm gave **32,087** hints from the local lineages, BUSCO ran offline, AUGUSTUS was trained (exon Sn 89.0%, Sp 85.9%) and run. BRAKER4 then stopped at step 16 of 32: `run_tsebra` needs more than the 3.75 GB that BRAKER4 gives its one-thread rules (1.8 M hint lines here).

**Fix** (`3b2f049`): besides the three rules that load the genome (P5), the rules that load all hints or whole gene sets get a fixed amount: 32 GB for TSEBRA, 16 GB for the others (`merge_hints`, `both_agree_rescue`, `fix_gtf`, `gene_support_summary`, ...). The real peak of TSEBRA is not known yet. Resubmitted; the dry run starts at `run_tsebra`.

## P11: *P. minor* functional: the UniRef50 search ran out of memory (2026-12-24)

Job 23432620 ended as FAILED with 13 of 19 steps done. The cause was the MMseqs2 search against UniRef50, which had failed on 2026-12-21, 2 min after it started (job 23433350, `OUT_OF_MEMORY` at 64 GB). The workflow runs with `--keep-going`, so the other steps continued, and the error was only noticed at the end. Check `grep "Error in rule"` in the Snakemake log during a run, not only the count of steps.

The blackgrass runs had 250 GB for the whole module. The SLURM profile from `setup.sh` gave each search 64 GB, and MMseqs2 plans for the memory of the node, not of the job.

**Fix** (`06397c1`): each search gets 20x the size of its database, between 64 and 250 GB (UniRef50: 245 GB; `mmseqs_mem_mb` overrides it), and `--split-memory-limit` is 80% of that, or of the machine's memory if smaller. The fixed value was removed from the profile. The dry run repeats only this search and the four steps after it.

*C. arvensis*: TSEBRA passed with the memory from P10.

## P12: *P. minor* functional result and delivery (2026-12-24)

Job 23576199 finished in 31 min (UniRef50 search, tables, GFF3). The functional GFF3 has the 790,012 lines of the structural one, with the same columns 1-8 and IDs.

| Genes | n |
|---|---|
| Total / in the table | 49,564 / 49,559 (5 have an incomplete CDS; gffread `-J` drops them; `Unknown Protein` in the GFF3) |
| NCBI hit / with GeneID | 47,602 (96.0%) / 46,301 |
| UniRef50 hit | 47,746 |
| InterPro domain / GO terms | 42,622 / 34,029 |
| `Unknown Protein` | 2,438 |

**Bug found in the check:** in `functional_annotation.tsv`, the "E-value; Bit score" of the UniRef50 and herbicide-resistance hits were the identity and the alignment length (`functional_merge.py` read columns 3 and 4 of the MMseqs2 output instead of 11 and 12). The hits themselves, the NCBI columns and the GFF3 are right. Fixed in `5046c7b`; the *P. minor* table was made again (job 23577815) and every value compared with the MMseqs2 output. The delivered tables of *A. palmeri*, blackgrass BASF and BAYER had the same error. They were corrected in Weed_lab on 2026-12-24 (only those two columns, from the delivered `tool_outputs/*_best_hit.out`; the same replacement on the old *P. minor* table gives exactly the file made by the pipeline). READMEs and md5sums updated.

**Delivered** (job 23577850): `Weed_lab/Phalaris_minor/PhaMi_v3/`. The October BRAKER3 annotation is now `PhaMi_v3_braker3/`. `Weed_lab/PhaMi_v3.functional.gff3` points to the new GFF3.

## P13: *C. arvensis* structural result (2026-12-24)

Job 23575034 finished in 2 h 27 min after the resume at TSEBRA.

| | *C. arvensis* v3 (BRAKER4 IsoSeq + Helixer) |
|---|---|
| Genes / mRNAs | 59,093 / 68,053 (55,801 BRAKER4 genes; Helixer added 3,292) |
| UTRs | 69.7% of mRNAs have both; 5': 31,902 from BRAKER4 (Iso-Seq), 15,730 from Helixer; 3': 31,646 BRAKER4, 15,986 Helixer |
| Internal stops / excluded models | 0 / 0 |
| BUSCO proteins (embryophyta_odb12, n=2026) | C:99.7% [S:2.7%, D:97.0%], F:0.1%, M:0.1% |
| AUGUSTUS after optimization | exon Sn 89.0% Sp 85.9% |

The v2 (MAKER) had 60,168 genes. Functional module submitted: **23587437**, with 20 CPUs for SignalP/TargetP (`a29d254`, `sigtarp_threads`): on one CPU TargetP took 29 h for *P. minor*.

## Log
- 2026-12-20: P1–P3; structural runs submitted.
- 2026-12-20: P4; *P. minor* BRAKER4 running (minimap2 on 48 CPUs), *C. arvensis* in EDTA.
- 2026-12-21: P5; both runs failed out of memory, fixed in the pipeline, resubmitted.
- 2026-12-21: P6; *P. minor* structural done, functional submitted; *C. arvensis* EDTA in the Helitron step.
- 2026-12-22: P7; *C. arvensis* EDTA out of memory again, real cause measured, fixed, resubmitted. *P. minor* functional at 8 of 19 steps.
- 2026-12-23: P8; *C. arvensis* EDTA done, soft-masking count fixed.
- 2026-12-24: P9; BUSCO server down, BRAKER4 made independent of it; *C. arvensis* resumes after GeneMark-ETP.
- 2026-12-24: P10; TSEBRA out of memory, fixed, resubmitted.
- 2026-12-24: P11; *P. minor* UniRef50 search out of memory, fixed, resubmitted.
- 2026-12-24: P12; *P. minor* functional done, v3 delivered to Weed_lab; e-value columns fixed.
- 2026-12-24: P13; *C. arvensis* structural done, functional submitted.
