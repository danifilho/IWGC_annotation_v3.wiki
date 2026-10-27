# IWGC Genome Annotation Pipeline v3: Wiki

Structural and functional genome annotation for the **International Weed Genomics Consortium (IWGC)**, built with Snakemake and Singularity.

- **Pre-processing** (BRAKER4 only): Illumina RNA-seq trimming (FastQC, fastp, MultiQC).
- **Structural:** **EDTA** soft-masking, then **BRAKER3** with proteins plus **PacBio Iso-Seq** reads, or **BRAKER4** with proteins plus Illumina RNA-seq (one genome-wide model). Produces a GFF3 with IWGC gene IDs, proteins, CDS and BUSCO.
- **Functional:** MMseqs2 (NCBI, UniRef50, herbicide resistance), InterProScan, Pfam, SignalP/TargetP and MultiLoc2. Produces one TSV and an **IWGC-format functional GFF3**.

The short how-to is in the [README](https://github.com/danifilho/IWGC_annotation_v3#readme). This wiki has the details.

## Pages

| Page | What it covers |
|---|---|
| [Installation and setup](Installation-and-Setup) | software, **container images with pull commands and verified versions**, input data, databases (incl. the required NCBI repair), working-directory layout |
| [Configuration](Configuration) | every key of `structural/config.yaml` and `functional/config.yaml` |
| [Running and outputs](Running-and-Outputs) | commands, checks, reruns, every output file |
| [Pre-processing](Pre-processing) | `pre_processing_IWGC.py`: RNA-seq trimming before a BRAKER4 run |
| [Structural pipeline](Structural-Pipeline) | each structural step with its tool, outputs and the result on *P. minor* |
| [Functional pipeline](Functional-Pipeline) | each functional step with its tool, outputs and the result on *P. minor* |
| [**Functional GFF3**](Functional-GFF3) | **exactly how the functional GFF3 is built, and what every column and attribute means** |
| [Troubleshooting](Troubleshooting) | 28 errors met in practice: message, cause and fix |
| [Validation](Validation) | how the pipeline and its outputs were tested |
| [*Phalaris minor* case study](Phalaris-minor-Case-Study) | why an earlier BRAKER run failed; BRAKER3 vs MAKER |
| [Changelog](Changelog) | what changed from v2 (MAKER, IWGC_Funcional) |
| [**Figuring out**](Figuring-Out) | lab notebook: tests and work in progress (currently *Amaranthus palmeri* with BRAKER4) |

## Related repositories
- [IWGC_Structural](https://github.com/danifilho/IWGC_Structural): MAKER-based v2 structural pipeline
- [IWGC_Funcional](https://github.com/danifilho/IWGC_Funcional): v2 functional pipeline
- [PattersonWeedLab/IWGC_annotation_pipeline](https://github.com/PattersonWeedLab/IWGC_annotation_pipeline): IWGC v1 pipeline

## Citations

If you use this pipeline, please cite the underlying tools:
- **BRAKER3:** Gabriel L. et al. (2024) *Genome Research* 34:769–777.
- **GeneMark-ETP:** Brůna T. et al. (2024) *Genome Research* 34:757–768.
- **AUGUSTUS:** Stanke M. et al. (2008) *Bioinformatics* 24:637–644.
- **TSEBRA:** Gabriel L. et al. (2021) *BMC Bioinformatics* 22:566.
- **minimap2:** Li H. (2018) *Bioinformatics* 34:3094–3100.
- **BUSCO:** Manni M. et al. (2021) *Mol Biol Evol* 38:4647–4654.
- **RepeatModeler2:** Flynn J.M. et al. (2020) *PNAS* 117:9451–9457.
- **InterProScan:** Jones P. et al. (2014) *Bioinformatics* 30:1236–1240.
- **MMseqs2:** Steinegger M. & Söding J. (2017) *Nat Biotechnol* 35:1026–1028.
- **AGAT:** Dainat J. *AGAT* (Zenodo).
- **SignalP 5.0:** Almagro Armenteros J.J. et al. (2019) *Nat Biotechnol* 37:420–423.
- **TargetP 2.0:** Almagro Armenteros J.J. et al. (2019) *Life Sci Alliance* 2:e201900429.
- **MultiLoc2:** Blum T. et al. (2009) *BMC Bioinformatics* 10:274.
- **HMMER:** Eddy S.R. (2011) *PLoS Comput Biol* 7:e1002195.
- **Pfam:** Mistry J. et al. (2021) *Nucleic Acids Res* 49:D412–D419.
