// Prepends the header to the collected per-sample NanoFilt rows
// ("<sample-id>\t<barcode>\t<run>\t<reads_in>\t<reads_kept>\t<PASS|FAIL>"),
// producing results/QC/filter_status.tsv. Also feeds the MultiQC report.

process WRITE_FILTER_STATUS {

    tag "filter-status"

    container 'staphb/samtools:1.22.1'   // just needs a shell + coreutils
    conda "${projectDir}/env/ont_env.yaml"

    // overwrite: with resume, a cached task would otherwise leave an older copy
    // in place (e.g. after changing min_reads back to an earlier value)
    publishDir { "${params.outdir}/QC" }, mode: params.publish_mode, overwrite: true

    input:
    path(rows)

    output:
    path("filter_status.tsv")

    script:
    """
    set -euo pipefail
    {
        printf 'sample-id\\tbarcode\\trun\\treads_in\\treads_kept\\tstatus\\n'
        cat ${rows}
    } > filter_status.tsv
    """
}
