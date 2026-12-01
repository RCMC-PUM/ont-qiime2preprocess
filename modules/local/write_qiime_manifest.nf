// Prepends the QIIME 2 header to the collected "<sample-id>\t<abs-path>" rows,
// producing a SingleEndFastqManifestPhred33V2-compatible file for the oriented
// FASTQs. This is a convenience for the downstream QIIME 2 import step; it does
// not run QIIME 2 itself.

process WRITE_QIIME_MANIFEST {

    tag "qiime2-manifest"

    container 'staphb/samtools:1.22.1'   // just needs a shell + coreutils
    conda "${projectDir}/env/ont_env.yaml"

    // overwrite: with resume, a cached task would otherwise leave an older manifest
    // in place (e.g. after changing min_reads back to an earlier value)
    publishDir { "${params.outdir}" }, mode: params.publish_mode, overwrite: true

    input:
    path(rows)          // [] when no sample passed filtering -> header-only manifest

    output:
    path("qiime2-manifest.tsv")

    script:
    def add_rows = rows ? "cat ${rows}" : ':'
    """
    set -euo pipefail
    {
        printf 'sample-id\\tabsolute-filepath\\n'
        ${add_rows}
    } > qiime2-manifest.tsv
    """
}
