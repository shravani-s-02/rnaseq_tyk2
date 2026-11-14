#!/usr/bin/env nextflow

nextflow.enable.types = true


include {FASTQC} from './modules/fastqc'
include {PARSEGTF} from './modules/parse_gtf'
include {STARINDEX} from './modules/star_index'
include {STARALIGN} from './modules/star_align'
include {MULTIQC} from './modules/multiqc'
include {VERSE} from './modules/verse'
include {CONCATCTS} from './modules/concat_cts'

workflow {
    main:
    read_ch = channel.fromPath(params.full_reads)
                    .splitCsv(header: true)
                    .map { row -> record(name: row.name, r1: file(row.r1), r2: file(row.r2))}
    fastqc_ch = read_ch.flatMap { it -> [record(name: it.name, fastq: it.r1), record(name: it.name, fastq: it.r2)]}

    fastqc_out = FASTQC(fastqc_ch)

    parsegtf_out = PARSEGTF(file(params.gtf))

    star_index_ch = STARINDEX(record(fasta:file(params.genome), gtf:file(params.gtf)))

    star_align_ch = STARALIGN(read_ch,  star_index_ch)

    multiqc_in = fastqc_out.map{it -> it.zip}
        .mix(star_align_ch.map{it -> it.logFile})
        .collect()
        .map{report -> report.toList()}

    multiqc_out = MULTIQC(multiqc_in)

    verse_in = star_align_ch.map { r -> record(bamFile: r.bamFile, gtfFile: file(params.gtf)) }
    verse_ch = VERSE(verse_in)

    concat_cts_in = verse_ch.collect().map{path -> path.toList()}

    concat_cts_out = CONCATCTS(concat_cts_in)
    
    publish:
    parse_gtf_file = parsegtf_out
    multiqc_report = multiqc_out
    counts_matrix = concat_cts_out
}

output {
    parse_gtf_file {}
    multiqc_report {}
    counts_matrix {}
}