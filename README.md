# Project 2: RNAseq

An end-to-end bulk RNA-seq analysis: a Nextflow pipeline that turns paired-end FASTQ reads into a gene counts matrix, followed by differential expression and pathway enrichment analysis in R. The analysis was done in two phases. In Phase 1 the samples' biology was unknown. In Phase 2 the results were compared with the source publication, a study of **TYK2** in human pancreatic / beta-cell development and its link to Type 1 diabetes.

- Project instructions: [Project 2 RNAseq](https://bu-bioinfo.github.io/bf528/projects/project_2_rnaseq/)
- Report guidelines: [Project 2 Report Guidelines](https://bu-bioinfo.github.io/bf528/projects/project_2_report/)
- Full write-up: [`rnaseq-report.Rmd`](rnaseq-report.Rmd) / [`rnaseq-report.html`](rnaseq-report.html)
- Pipeline specification and validation table: [`specifications.md`](specifications.md)

---

## 1. Nextflow pipeline

![workflow](project-2-workflow-diagram.svg)

| Step | Tool (version) | Key settings | Module |
|---|---|---|---|
| Read QC | FastQC 0.12.1 | defaults | `modules/fastqc` |
| Genome index | STAR 2.7.11b | `--runMode genomeGenerate` with GENCODE v45 GTF | `modules/star_index` |
| Alignment | STAR 2.7.11b | `--outSAMtype BAM Unsorted`, `--readFilesCommand zcat` | `modules/star_align` |
| QC aggregation | MultiQC 1.33 | FastQC zips + STAR `Log.final.out` | `modules/multiqc` |
| Quantification | VERSE 0.1.5 | `-t exon -g gene_id -z 3 -s 2` (intersection-nonempty, reverse-stranded) | `modules/verse` |
| Counts matrix | pandas ([`bin/concat_cts.py`](bin/concat_cts.py)) | joins per-sample `.exon.txt` on gene ID | `modules/concat_cts` |
| Gene ID → name map | Python ([`bin/parse_gtf.py`](bin/parse_gtf.py)) | parses `gene_id` / `gene_name` from `gene` rows of the GTF | `modules/parse_gtf` |

- **Reference:** GRCh38 primary assembly + GENCODE v45 annotation.
- **Samples:** 6 paired-end libraries, `control_rep1-3` and `exp_rep1-3` ([`full_samplesheet.csv`](full_samplesheet.csv)). [`subset_samplesheet.csv`](subset_samplesheet.csv) holds a small subset for testing.
- **Execution:** uses Nextflow typed records (`nextflow.enable.types`). Every process has a `stub:` block for dry runs. Containers run through Singularity. An SGE `cluster` profile sets resource labels (`process_single/low/medium/high`), and STAR runs on AVX2 nodes ([`nextflow.config`](nextflow.config)).
- **Published outputs:** `multiqc_report.html`, `counts_matrix.tsv`, `gene_mapping.csv`.

```bash
nextflow run main.nf -profile singularity,cluster          # full run
nextflow run main.nf -profile singularity,local -stub-run  # dry run with placeholder outputs
```

## 2. Read quality control

- 84.5M–118.9M reads per sample. Adapter content was 0.01–0.55%.
- Overrepresented sequences made up less than 1% of reads. FastQC flagged duplication levels, which is expected for RNA-seq.
- 79M–110M uniquely mapped reads per sample, and 3M–5.2M multimapped.
- **Conclusion:** the libraries are high quality and fit for downstream analysis.

## 3. Differential expression (DESeq2)

- **Filtering:** genes were kept if they had ≥ 10 raw counts in at least 3 samples (the smallest group size, following the DESeq2 vignette). This took the matrix from **63,241 to 20,194 genes**.
- **Model:** `~ condition` (control vs exp), contrast `exp` vs `control`.
- **Sample QC:** in the VST-normalized PCA and the sample-distance heatmap, samples mostly cluster by condition, with one outlier in the experimental group. All 6 samples were kept because there are so few replicates.

**Significant genes**

| Threshold | Up | Down | Total |
|---|---|---|---|
| padj < 0.05 (my analysis) | 594 | 714 | 1,308 |
| padj < 0.01 (paper's threshold) | 350 | 427 | 777 |
| Reported in paper (padj < 0.01) | 350 | 427 | 777 |

**Top DE genes by padj:** RPS4Y1 (log2FC −8.98), PNPO (−4.06), ENSG00000289575 (+3.70), PCDHGA10 (+4.46), YPEL3-DT (−2.40), LINC02506, SLC2A14 (+4.67), ENSG00000286339, ENSG00000289456, RPS3AP6.

Gene lists for enrichment are saved as [`up_genes.txt`](up_genes.txt), [`down_genes.txt`](down_genes.txt), [`sig_genes.txt`](sig_genes.txt) and [`background.txt`](background.txt).

![volcano](gene_volcano.png)

## 4. Pathway enrichment

**Enrichr** (GO Biological Process 2023, KEGG 2021 Human). Up- and down-regulated genes were submitted separately so the direction of change is kept. Top upregulated GO terms include negative regulation of blood coagulation, fibrinolysis / plasminogen activation, **extracellular matrix organization**, regulation of apoptosis, and kidney development.

**fgsea** (MSigDB C2 canonical pathways, genes ranked by log2FC, padj < 0.05):

| Direction | Top pathways |
|---|---|
| **Up** | PID p53 downstream pathway, PID TAp63 pathway, Reactome extracellular matrix organization, Reactome assembly of collagen fibrils, KEGG Medicus IGF/IGF1R–RAS–ERK |
| **Down** | Reactome neuronal system, transmission across chemical synapses, potassium channels, signaling by GPCR, WP cell lineage map for neuronal differentiation, nicotine / synaptic pathways |

![fgsea](fgsea_reactome_bar.png)

Enrichr and fgsea agree on **extracellular matrix / collagen fibril** pathways being upregulated. None of the top 10 DE genes appear in the leading fgsea pathways.

## 5. Findings and interpretation

**Phase 1 (blind):** the down-regulated neuronal, synaptic and GPCR pathways, together with the up-regulated ECM, collagen and p53 pathways, were read as *neurodegeneration with an injury response*.

**Phase 2 (informed, compared with the TYK2 / T1D paper):**
- At the authors' FDR cutoff (padj < 0.01), the pipeline reproduces the paper's DE gene counts exactly: **350 up / 427 down**.
- The main enrichment patterns match the paper: ECM / collagen fibril pathways up, and neuronal / ion-channel pathways down.
- The Phase 1 *neurodegeneration* interpretation was wrong. In the context of pancreatic endocrine development, the neuronal signal most likely reflects a **weaker neurogenic / endocrine program** rather than neuronal loss.
- *Kidney development* (seen in Enrichr) is not among the authors' reported pathways.

**Sources of discrepancy with the paper**
1. FDR threshold: 0.05 here vs 0.01 in the paper.
2. Count filtering: ≥ 10 counts in ≥ 3 samples here vs removing genes with < 50 reads in the paper.
3. Gene sets: all of C2 here vs only Reactome and KEGG in the paper. This broader set likely explains the extra pathways such as kidney development.

**Proposed validation / follow-up:** qPCR of key DE genes and a replicate experiment, then single-cell RNA-seq and ATAC-seq. The authors also validated their results with qPCR and scRNA-seq.

## Repository layout

```
main.nf, nextflow.config     Nextflow workflow and profiles
modules/                     One process per tool (FastQC, STAR index/align, MultiQC, VERSE, concat, parse GTF)
bin/                         Python helpers (concat_cts.py, parse_gtf.py)
envs/                        Conda env specs pinning tool versions
rnaseq-report.Rmd / .html    DESeq2, Enrichr and fgsea analysis and write-up
*_genes.txt, background.txt  DE gene lists for enrichment
gene_volcano.png, fgsea_reactome_bar.png   Replicated paper figures (3C, 3F)
report-*.html                Nextflow execution reports
```
