#!/usr/bin/env nextflow

nextflow.enable.types = true

process CONCATCTS{
    label 'process_single'
    container 'ghcr.io/bu-cds-bf528/biopython:latest'

    input:
    inputFile: Path

    output:
    record(mapping: file("gene_mapping.csv"))

    script:
    """
    parse_gtf.py -i ${inputFile} -o gene_mapping.csv
    """

    stub:
    """
    touch gene_mapping.csv
    """
}