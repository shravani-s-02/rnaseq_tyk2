# RNA-seq Analysis of TYK2 in Human Pancreatic Development

A reproducible, containerized **Nextflow** pipeline that processes paired-end bulk RNA-seq data, from
raw reads to a gene counts matrix, followed by differential expression and pathway enrichment analysis
in R. The analysis was done in two phases: in Phase 1 the samples' biology was unknown; in Phase 2 the
results were compared with the source publication, a study of **TYK2** in human pancreatic / beta-cell
development and its link to Type 1 diabetes.

Built for BF528 (Applications in Translational Bioinformatics) at Boston University.

- Project instructions: [Project 2 RNAseq](https://bu-bioinfo.github.io/bf528/projects/project_2_rnaseq/)
- Report guidelines: [Project 2 Report Guidelines](https://bu-bioinfo.github.io/bf528/projects/project_2_report/)

## Highlights

- 7 modular Nextflow processes using static typing (`nextflow.enable.types`) and record-based channels
- Every step runs in a pinned Singularity container; matching conda environments are in `envs/`
- Runs on an SGE HPC cluster, and `-stub-run` checks the workflow logic without running any tools
- Reproduces the paper's differential expression results exactly at its FDR cutoff (**350 up / 427 down**)
- Downstream report (`rnaseq-report.Rmd` / `rnaseq-report.html`) compares the results against the published study

## Pipeline Overview

![workflow](project-2-workflow-diagram.svg)

| Stage | Tools | Key choices |
|---|---|---|
| QC | FastQC 0.12.1, MultiQC 1.33 | FastQC zips + STAR `Log.final.out` aggregated |
| Genome index | STAR 2.7.11b | `--runMode genomeGenerate` with the GENCODE v45 GTF |
| Alignment | STAR 2.7.11b | `--outSAMtype BAM Unsorted`, `--readFilesCommand zcat` |
| Quantification | VERSE 0.1.5 | `-t exon -g gene_id -z 3 -s 2` (intersection-nonempty, reverse-stranded) |
| Counts matrix | pandas ([`bin/concat_cts.py`](bin/concat_cts.py)) | Joins per-sample `.exon.txt` on gene ID |
| Gene ID → name map | Python ([`bin/parse_gtf.py`](bin/parse_gtf.py)) | Parses `gene_id` / `gene_name` from `gene` rows of the GTF |
| Differential expression | DESeq2 | Keep genes with ≥ 10 counts in ≥ 3 samples; `~ condition`, `exp` vs `control` |
| Enrichment | Enrichr, fgsea | GO BP 2023 + KEGG 2021 Human (Enrichr); MSigDB C2 canonical, ranked by log2FC (fgsea) |

## Data

Six paired-end libraries, `control_rep1-3` and `exp_rep1-3`, about 85 to 119M reads per sample. The
sample sheets list `name,r1,r2`:

- `full_samplesheet.csv`: the full data (default)
- `subset_samplesheet.csv`: a small subset of reads for quick tests

Reference paths (GRCh38 primary assembly, GENCODE v45 GTF) are set in `nextflow.config`.

## Usage

Requires Nextflow (≥ 25.x) and Singularity.

```bash
# Check the workflow logic without running any tools
nextflow run main.nf -profile singularity,local -stub-run

# Full run on an SGE cluster with containers
nextflow run main.nf -profile singularity,cluster
```

`resume = true` is set in the config, so the STAR index is reused on later runs. STAR runs on AVX2
nodes (`-l avx2`). To test on the subset, point `params.full_reads` in `main.nf` at `params.subset_reads`.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `multiqc_report.html` | Combined QC report (FastQC + STAR) |
| `counts_matrix.tsv` | Gene × sample raw counts matrix |
| `gene_mapping.csv` | Ensembl gene ID → gene name map |

The R report then writes the DE gene lists (`up_genes.txt`, `down_genes.txt`, `background.txt`) and
the replicated paper figures (`gene_volcano.png`, `fgsea_reactome_bar.png`).

## Key Results

- 84.5M to 118.9M reads per sample, 0.01% to 0.55% adapter content, and 79M to 110M uniquely mapped
  reads per sample. The libraries are high quality.
- Filtering kept **20,194 of 63,241 genes**. Samples mostly cluster by condition in the PCA, with one
  outlier in the experimental group; all 6 samples were kept because there are so few replicates.
- **1,308 DE genes at padj < 0.05** (594 up / 714 down). At the paper's padj < 0.01 cutoff the
  pipeline gives **350 up / 427 down, matching the paper exactly**.
- Enrichr and fgsea agree on **extracellular matrix / collagen fibril** pathways being upregulated.
  fgsea also finds p53 / TAp63 pathways up, and neuronal, synaptic, potassium channel and GPCR
  pathways down.
- **Phase 1 (blind)** read the results as neurodegeneration with an injury response. **Phase 2**
  showed this was wrong: in pancreatic endocrine development the neuronal signal most likely reflects
  a **weaker neurogenic / endocrine program** rather than neuronal loss.
- Differences from the paper come from the FDR threshold (0.05 vs 0.01), count filtering (≥ 10 counts
  in ≥ 3 samples vs < 50 reads removed), and gene sets (all of C2 vs Reactome + KEGG only, which likely
  explains the extra *kidney development* pathway). They are discussed in the report.

![volcano](gene_volcano.png)
![fgsea](fgsea_reactome_bar.png)

See `rnaseq-report.html` for the full analysis, figures and discussion.

## Use of AI Assistance

I built the Nextflow pipeline and ran the analysis myself without AI assistance. I used
[Claude Code](https://claude.com/claude-code), Anthropic's AI coding assistant, only to help write the
plotting code in `rnaseq-report.Rmd` (e.g. the volcano plot and fgsea bar chart). The analysis
decisions (filtering thresholds, DESeq2 model, enrichment gene sets) and the written interpretation
and discussion in the report are my own.

## Repository Layout

```
main.nf                  # Workflow definition and published outputs
nextflow.config          # Parameters, references, profiles (cluster/singularity/conda/local)
modules/                 # One folder per process (FastQC, STAR index/align, MultiQC, VERSE, concat, parse GTF)
bin/                     # Python helpers (concat_cts.py, parse_gtf.py)
envs/                    # Pinned conda environments matching the container versions
rnaseq-report.Rmd / .html # DESeq2, Enrichr and fgsea analysis and comparison with the published study
specifications.md        # Step-by-step pipeline specification and validation table
*_genes.txt, background.txt # DE gene lists for enrichment
report-*.html            # Nextflow execution report (final run)
```

## Reference

Chandra V, Ibrahim H, et al. *The type 1 diabetes gene TYK2 regulates β-cell development and its
responses to interferon-α.* Nat Commun. 2022;13:6363. doi:[10.1038/s41467-022-34069-z](https://doi.org/10.1038/s41467-022-34069-z)
([PMC9606380](https://pmc.ncbi.nlm.nih.gov/articles/PMC9606380/)).
