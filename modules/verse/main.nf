#!/usr/bin/env nextflow

nextflow.enable.types = true

record VerseRec{
    bamFile:Path
    gtfFile:Path
}

process VERSE{
    label 'process_low'
    container 'ghcr.io/bu-cds-bf528/verse:latest'

    input:
    verseInput:VerseRec

    output:
    file('*.exon.txt')

    script:
    """
    verse -a ${verseInput.gtfFile} -t 'exon' -g gene_id -z 3 -s 2 -o ${verseInput.bamFile.simpleName} ${verseInput.bamFile}
    """

    stub:
    """
    touch ${verseInput.bamFile.simpleName}.exon.txt
    """

}