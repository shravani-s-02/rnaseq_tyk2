#!/usr/bin/env nextflow

nextflow.enable.types = true

record StarRec{
    fasta:Path
    gtf:Path
}


process STARINDEX{
    label 'process_high'
    container 'ghcr.io/bu-cds-bf528/star:latest'

    input:
    files:StarRec

    output:
    file('star_index')

    script:
    """
    mkdir star_index
    STAR  --runThreadN $task.cpus --runMode genomeGenerate --genomeDir star_index --genomeFastaFiles ${files.fasta} --sjdbGTFfiles ${files.gtf}
    """

    stub:
    """
     mkdir star_index
     touch star_index/${files.fasta}.Log.final.out
    """
}