#!/usr/bin/env nextflow

nextflow.enable.types = true

record FastqRec{
    name: String
    r1: Path
    r2: Path
}

process STARALIGN{
    label 'process_high'
    container 'ghcr.io/bu-cds-bf528/star:latest'

    input:
    paths: FastqRec
    index: Path

    output:
    record(bamFile:file("*.bam"), logFile:file("*.Log.final.out"))

    script:
    """
    STAR --runThreadN $task.cpus --genomeDir ${index} --readFilesIn ${paths.r1} ${paths.r2} --readFilesCommand zcat --outFileNamePrefix ${paths.name}. --outSAMtype BAM Unsorted
    """

    stub:
    """
    touch ${paths.name}.bam 
    touch ${paths.name}.Log.final.out
    """
}