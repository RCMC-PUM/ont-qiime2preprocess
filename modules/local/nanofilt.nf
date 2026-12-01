process NANOFILT {

    tag { meta.id }

    container 'cautree/nanofilt:latest'
    conda "${projectDir}/env/ont_env.yaml"

    publishDir { "${params.outdir}/filtered/${meta.run}/${meta.barcode}" }, mode: params.publish_mode

    input:
    tuple val(meta), path(fastq)

    output:
    // READS_IN / READS_KEPT: read counts before and after filtering. main.nf uses
    // READS_KEPT to drop (and flag) samples left with fewer than params.min_reads.
    tuple val(meta), path("${meta.id}_${meta.barcode}.filtered.fastq"), env('READS_IN'), env('READS_KEPT'), emit: fastq

    script:
    // NanoFilt reads from stdin and writes to stdout (single-threaded).
    // Both FASTQs hold 4 lines per read (samtools fastq / Biopython write no wrapped lines).
    """
    set -euo pipefail

    NanoFilt \\
        --length ${params.min_len} \\
        --maxlength ${params.max_len} \\
        -q ${params.qscore} \\
        < ${fastq} \\
        > ${meta.id}_${meta.barcode}.filtered.fastq

    READS_IN=\$(( \$(wc -l < ${fastq}) / 4 ))
    READS_KEPT=\$(( \$(wc -l < ${meta.id}_${meta.barcode}.filtered.fastq) / 4 ))
    """
}
