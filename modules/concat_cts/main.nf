#!/usr/bin/env nextflow

nextflow.enable.types = true

process CONCATCTS{
    label 'process_medium'
    container 'ghcr.io/bu-cds-bf528/pandas:latest'

    input:
    inputFile: List<Path>

    output:
    file("counts_matrix.tsv")

    script:
    """
    concat_cts.py -i ${inputFile.join(" ")} -o counts_matrix.tsv
    """

    stub:
    """
    touch counts_matrix.tsv
    """
}