# Figuring out: SignalP and TargetP

[← Figuring out](Figuring-Out)

The functional pipeline runs SignalP 5.0b and TargetP 2.0 from one image, `sigtarp.sif`. The SignalP licence does not let us distribute that image, so a new user has to get the program on their own. This page records the problem, how other pipelines handle it, and a test of what we would lose (or gain) with tools that can be downloaded freely.

**Status (2026-12-23): implemented and tested on the branch `signalp-optional`, not on `main` yet ([S9](#s9-implementation-branch-signalp-optional)).**
- **TargetP 2.0 can be downloaded automatically.** Its authors publish the Linux program on GitHub (CC BY-NC-SA 4.0). It gives the same result as our copy on 7,635 of 7,635 proteins, except for the class names ([S4](#s4-is-the-github-targetp-the-same-as-ours)).
- **TargetP does the job of SignalP.** On plant proteins with experimental evidence it finds 99.0 % of the signal peptides (SignalP: 96.5 %) ([S5](#s5-which-tool-is-right)).
- **DeepSig (GPL) is not a good replacement for plants:** it finds 81.2 %.
- **Decision:** TargetP by default, SignalP optional ([S7](#s7-proposal)). The lab keeps running both.

## Contents

- [S1. The problem](#s1-the-problem)
- [S2. What other pipelines do](#s2-what-other-pipelines-do)
- [S3. Candidates](#s3-candidates)
- [S4. Is the GitHub TargetP the same as ours?](#s4-is-the-github-targetp-the-same-as-ours)
- [S5. Which tool is right?](#s5-which-tool-is-right)
- [S6. Agreement on our genomes](#s6-agreement-on-our-genomes)
- [S7. Proposal](#s7-proposal)
- [S8. How to repeat the test](#s8-how-to-repeat-the-test)
- [S9. Implementation: branch signalp-optional](#s9-implementation-branch-signalp-optional)

---

## S1. The problem

`sigtarp.sif` is a public base image (Debian + Perl) plus two programs downloaded from DTU Health Tech. The DTU academic licence is for internal research use at one site and does not allow giving the program to third parties, also not as a part of other software. So:

- the recipe (`functional/containers/sigtarp.def`) can be public, the built image cannot;
- every new user has to fill in the DTU form, download two files and build the image;
- "there is a public container" is not enough. We looked at the history of two on Docker Hub, without pulling them: `interpro/signalp` seems to have only the Python environment, not SignalP, and `doejgi/signalp:v5` has SignalP 5.0b, but we found no statement that DTU allows it.

This is our reading of the licences, not legal advice.

**Same kind of restriction, different tool:** GeneMark, inside the BRAKER image, is free only for academic, non-profit and U.S. government users ([licence](https://genemark.bme.gatech.edu/license_download.cgi)). The pipeline README should say so.

## S2. What other pipelines do

Widely used pipelines do depend on restricted software. They differ in how they handle it:

| Approach | Example |
|---|---|
| Off by default; the user gets the licence and the files | [InterProScan 5](https://interproscan-docs.readthedocs.io/en/v5/ActivatingLicensedAnalyses.html): SignalP, TMHMM, Phobius |
| The installer takes the files the user downloaded | [Predector](https://github.com/ccdmb/predector): SignalP, TargetP, TMHMM, Phobius. It also runs DeepSig |
| Left out of the image, with a note | [funannotate2](https://github.com/nextgenusfs/funannotate2): GeneMark |
| Placeholder package plus a "register" command | [Bioconda](https://bioconda.github.io/contributor/guidelines.html): old GATK |
| Shipped in the image, with a note on commercial use | [BRAKER4](https://github.com/Gaius-Augustus/BRAKER4): GeneMark |

The common rule: the core works without the restricted tool, and the tool is an option.

## S3. Candidates

| Tool | Licence | Trained models available without a form? | Tested? |
|---|---|---|---|
| SignalP 5.0b (current) | DTU academic | No | Yes |
| SignalP 6.0 | DTU academic; [development code](https://github.com/fteufel/signalp-6.0) CC BY-NC-ND | No | No |
| [TargetP 2.0](https://github.com/JJAlmagro/TargetP-2.0) (current) | GitHub: CC BY-NC-SA 4.0 (non-commercial) | Yes, `targetp-2.0.Linux.tar.gz` (557 MB, Git LFS) | Yes |
| [DeepSig 1.2.5](https://github.com/BolognaBiocomp/deepsig) | GPL-3.0 | Yes, Bioconda / biocontainers | Yes |
| [TMbed](https://github.com/BernhoferM/TMbed) | Apache-2.0 | Yes, plus a 2.25 GB language model; GPU recommended | No |
| [USPNet](https://github.com/ml4bio/USPNet) | MIT | Not checked | No |

## S4. Is the GitHub TargetP the same as ours?

Not the same file: the GitHub program is an earlier build (June 2019) with older class names.

| Ours | `noTP` | `mTP` | `cTP` | `luTP` |
|---|---|---|---|---|
| GitHub | `OTHER` | `MT` | `CH` | `TH` |

Both were run on the 7,635 proteins of S5. After renaming the classes, **7,635 of 7,635 lines are identical**: class, all probabilities, cleavage site. A pipeline that uses the GitHub file only has to rename the classes.

sha256 of the GitHub file: `e3767a5b674233be6d19b7f8f67826c096ccdec16d607329a6eb758055142cfe`.

## S5. Which tool is right?

**Proteins.** Swiss-Prot, eukaryotes, complete sequences, downloaded 2026-12-22 (7,635 in total):
- *with signal peptide:* a signal peptide with experimental evidence (ECO:0000269);
- *without:* plant proteins with an experimental transit peptide (chloroplast or mitochondrion), and proteins with experimental evidence for the cytosol or nucleus, no signal or transit peptide annotated, and no mention of a secretory compartment. The cytosol/nucleus proteins of non-plants are only those added since May 2018.

**Seen or not seen.** Most of these proteins were used to train the tools, which makes the tools look better than they are. So the results are also given for:
- *unseen:* the protein is not in the training data of SignalP 5 or TargetP 2;
- *strict:* unseen, and no training protein is similar to it (MMseqs2: ≥ 30 % identity over ≥ 50 % of the first 200 residues).

We did not check the DeepSig training data, so "unseen" may favour DeepSig.

**Plants**

| Tool | All (314 with / 3,757 without): found | False positives | MCC (95 % CI) | Unseen (31 / 1,441): found | False positives | MCC (95 % CI) |
|---|---|---|---|---|---|---|
| SignalP 5 | 96.5 % | 6 | 0.970 (0.956–0.984) | 31 of 31 | 6 | 0.913 (0.846–0.969) |
| **TargetP 2** | **99.0 %** | 8 | **0.981** (0.971–0.991) | 31 of 31 | 8 | 0.889 (0.826–0.954) |
| TargetP 2, SP probability ≥ 0.8 | 96.2 % | 4 | 0.972 (0.960–0.984) | 31 of 31 | 4 | 0.940 (0.878–0.984) |
| DeepSig | 81.2 % | 8 | 0.879 (0.850–0.905) | 29 of 31 | 5 | 0.891 (0.809–0.954) |
| 2 of the 3 tools | 96.5 % | 5 | 0.972 (0.960–0.985) | 31 of 31 | 5 | 0.926 (0.856–0.984) |

**Other eukaryotes** (more unseen proteins, but TargetP ran in plant mode, as in the pipeline)

| Tool | Unseen (264 / 907): found | False positives | MCC (95 % CI) | Strict (136 / 588): found | MCC (95 % CI) |
|---|---|---|---|---|---|
| SignalP 5 | 97.0 % | 0 | 0.980 (0.966–0.993) | 95.6 % | 0.973 (0.954–0.991) |
| TargetP 2 | 97.0 % | 2 | 0.975 (0.958–0.990) | 96.3 % | 0.968 (0.945–0.991) |
| TargetP 2, SP probability ≥ 0.8 | 96.6 % | 1 | 0.975 (0.958–0.990) | 95.6 % | 0.968 (0.941–0.986) |
| DeepSig | 89.0 % | 0 | 0.929 (0.906–0.953) | 86.0 % | 0.913 (0.875–0.950) |
| 2 of the 3 tools | 96.6 % | 0 | 0.978 (0.966–0.990) | 95.6 % | 0.973 (0.954–0.991) |

**What this says**
- SignalP and TargetP are equally good here: their confidence intervals overlap in every group. Nothing measurable is lost without SignalP.
- DeepSig misses more signal peptides, clearly so in the larger groups.
- **Combining tools does not help.** "2 of 3" is no better than TargetP alone or SignalP alone.
- A cut-off of 0.8 on the TargetP probability gives fewer false positives and finds slightly fewer signal peptides. It suits a strict list of secreted proteins; the gain is within the noise of this test.
- The exact cleavage site is less reliable than the yes/no answer: about 82–85 % right for all plant proteins, 68 % for the 31 unseen ones (SignalP and TargetP).

**Limits**
- Only 31 unseen plant proteins with a signal peptide (10 in the strict group, too few to compare tools).
- The proteins without a signal peptide are easy cases. Membrane proteins of the secretory pathway, a known source of false positives, are mostly left out, so real false-positive rates are higher.
- These are correct, curated proteins. In an annotation, a wrong gene start removes or invents a signal peptide, and no predictor can repair that.

**Speed** (7,635 proteins, 8 CPUs): SignalP 100 s; DeepSig 466 s; TargetP 44 min in one piece, or 4–5 min in 8 parallel parts.

## S6. Agreement on our genomes

Proteins with a signal peptide in the delivered v3 annotations:

| | AmaPa | AloMy_BASF | AloMy_BAYER |
|---|---|---|---|
| Proteins compared | 25,356 | 62,508 | 60,451 |
| SignalP | 2,917 | 6,241 | 5,740 |
| TargetP | 3,449 | 7,489 | 6,905 |
| Both | 2,866 | 6,097 | 5,621 |
| **SignalP calls also found by TargetP** | **98.3 %** | **97.7 %** | **97.9 %** |
| Only SignalP / only TargetP | 51 / 583 | 144 / 1,392 | 119 / 1,284 |
| Same cleavage site, when both call one | 89 % | 83 % | 83 % |

- TargetP calls 18–20 % more proteins. 63–76 % of the extra ones have a probability below 0.8.
- AmaPa with TargetP ≥ 0.8: 3,000 proteins, 95.5 % of the SignalP calls, and 92.9 % of them are also SignalP calls.
- AmaPa with DeepSig: 2,309 proteins, 73.9 % of the SignalP calls.

## S7. Proposal

Items 1, 2, 5 and the digests of item 6 are on the branch (S9). Without SignalP the column says `not run`, not `N/A`, because `N/A` already means "no signal peptide".

1. **TargetP by default**, downloaded by `setup.sh` from the authors' repository, checked by sha256, classes renamed. With a note that it is for non-commercial use, and a switch to turn it off.
2. **SignalP optional**, for users with their own copy. Without it, its column is `N/A`; the signal peptide is in the TargetP column.
3. **No DeepSig and no voting:** more to maintain, no better result.
4. **Write the TargetP probability next to the class** and suggest ≥ 0.8 for a strict list.
5. **Run TargetP in parallel parts.**
6. **Containers:** pin every image by hash (`braker3:latest` and `braker3:isoseq` are not even pinned by version) and list them. Test the public MultiLoc2 image (`ndhallbiologist/multiloc2`) against ours. EDTA is the public biocontainers image plus GNU grep, sed, gawk and findutils, because EDTA fails with the busybox grep of that image.

## S8. How to repeat the test

Folder: `/mnt/gs21/scratch/dasilvaf/IWGC_annotation/signal_peptide_test/`. In this wiki's repository, `validation/signal_peptide/` has the protein list (`set.tsv`), the script that built it (`build.py`), the scoring script (`evaluate.py`) and its full output (`summary.txt`).

```bash
# SignalP must be called from its own folder, or by name inside a shell
singularity exec sigtarp.sif bash -c "cd /external/signalp-5.0b/bin && ./signalp -fasta set.fa -org euk -format short -gff3 -prefix sp5"
singularity exec sigtarp.sif targetp -fasta set.fa -org pl -format short -prefix tp_ours
singularity exec sigtarp.sif targetp_github/TargetP-2.0/bin/targetp -fasta set.fa -org pl -format short -prefix tp_github
# the DeepSig image does not set DEEPSIG_ROOT and stops without it
export SINGULARITYENV_DEEPSIG_ROOT=/usr/local/share/deepsig
singularity exec deepsig.sif deepsig -f set.fa -o ds_set.gff3 -k euk -t 8
mmseqs easy-search first200.fa train.fa hits.m8 tmp -s 7.5 -e 1e-3 --format-output query,target,pident,qcov,evalue
python3 evaluate.py set.tsv results/
```

| Job | What | Result |
|---|---|---|
| 23464133, 23464461 | Images and the GitHub TargetP | First stopped on `DEEPSIG_ROOT`; second fetched everything and ended on the difference between the two TargetP copies (S4) |
| 23464616, 23464831 | SignalP, DeepSig, MMseqs2; TargetP in one piece | SignalP failed when called by `singularity exec … signalp` (looks for its models in the wrong folder), fine in the second job |
| 23466547 | TargetP, both copies, 8 parts each | Done; used in S4 and S5 |

---

## S9. Implementation: branch `signalp-optional`

**What changes**
- `setup.sh` downloads TargetP from its authors' repository and checks the sha256 (`--no-targetp` turns it off). The class names are translated.
- SignalP runs only with your own copy: `functional/inputs/signalp/` or `--signalp DIR` (`--no-signalp` turns it off).
- There is no `sigtarp.sif` any more. Both programs run from `functional/tools/` inside a public Debian image, so there is no image to build for them.
- TargetP runs in parallel parts, joined in the input order.
- All images that `setup.sh` pulls, and the base images of EDTA and MultiLoc2, are fixed by digest (`CONTAINERS.md`). `braker3:latest`, used for BRAKER3 without Iso-Seq, became `v3.1.1`. The images that BRAKER4 pulls itself are still fixed by tag.

**Test on *A. palmeri*** (2026-12-22, job 23480181, 32 cores). The finished results of the long steps (MMseqs2, InterProScan, Pfam, MultiLoc2) were copied from the delivered run; SignalP, TargetP, the table and the GFF3 were made again.

| | Table (25,356 proteins) | Functional GFF3 |
|---|---|---|
| With SignalP | identical to the delivered file | identical, except the date line |
| Without SignalP | only the SignalP column differs: `not run` | identical, except the date line |

This part of the workflow took 39 min.

**What failed on the way**

| Job | Problem | Fix |
|---|---|---|
| 23478653 | `build --fakeroot` refused on node `skl-138` (no `/etc/subuid` entry, and no `--ignore-fakeroot-command` there) | no image to build for these two tools. EDTA and MultiLoc2 still need a build and can hit this |
| 23478653, 23479507 | the lab image `sigtarp.sif` opens, but SignalP is "not found" or "Permission denied" on some nodes (`skl-138`, `amr-005`): its folders inside are readable by the owner only (`drwxr-x---`) | `setup.sh` gives read permission to everything in `tools/` |
| 23479507 | TargetP: `asset: open targetp: no such file` | TargetP finds its models only when called by its full path, SignalP only when called by its name |

**Not tested yet:** a SignalP `.tar.gz` as downloaded from DTU (the test used the unpacked folder), a complete run from raw inputs, and pulling every image by digest (done for gffread, samtools and Debian).
