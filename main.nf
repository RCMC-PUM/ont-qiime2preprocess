#!/usr/bin/env nextflow
/*
 * EPICARD ONT 16S rRNA preprocessing
 * BAM -> FASTQ -> QC -> length/quality filter -> [drop samples with < min_reads] -> QC -> strand orientation -> MultiQC
 */

include { SAMTOOLS_FASTQ                 } from './modules/local/samtools_fastq.nf'
include { NANOPLOT_RAW ; NANOPLOT_FILT   } from './modules/local/nanoplot.nf'
include { NANOFILT                       } from './modules/local/nanofilt.nf'
include { VSEARCH_ORIENT                 } from './modules/local/vsearch_orient.nf'
include { MULTIQC                        } from './modules/local/multiqc.nf'
include { WRITE_QIIME_MANIFEST           } from './modules/local/write_qiime_manifest.nf'
include { WRITE_FILTER_STATUS            } from './modules/local/write_filter_status.nf'

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

// Resolve a manifest path: absolute stays as-is, relative is anchored at params.input_dir
def resolvePath(p) {
    def pp = (p as String).trim()
    def f  = file(pp)
    return f.isAbsolute() ? f : file("${params.input_dir}/${pp}")
}

// Read count (a process env() output, i.e. a string, or a param) -> number
def asCount(n) {
    return (n as String).trim() as long
}

// First non-empty value among the given manifest columns ('' if none)
def column(row, names) {
    def v = names.collect { n -> row[n] }.find { x -> x?.trim() }
    return v ? v.trim() : ''
}

// One manifest row -> [ meta, [bam(s)] ]
// Columns: id (or sample_id / patient_id), barcode, run (or run_name), bam_path
def manifestEntry(row) {
    def meta = [
        id      : column(row, ['id', 'sample_id', 'patient_id']),
        barcode : column(row, ['barcode']),
        run     : column(row, ['run', 'run_name'])
    ]
    if( !meta.id || !meta.barcode )
        error "Manifest row missing id/barcode (columns: id or sample_id or patient_id, barcode, run or run_name, bam_path): ${row}"

    def rawp = column(row, ['bam_path'])
    if( !rawp )
        error "Manifest row '${meta.id}' has an empty bam_path"

    def bamref = resolvePath(rawp)
    def bams
    if( params.merge_barcode_bams ) {
        // Combine every chunk MinKNOW/dorado wrote for this barcode
        bams = files("${bamref.parent}/*.bam").sort()
        if( !bams )
            error "No .bam files found in ${bamref.parent} (sample ${meta.id})"
    }
    else {
        if( !bamref.exists() )
            error "BAM not found for sample ${meta.id}: ${bamref}"
        bams = [ bamref ]
    }
    return tuple(meta, bams)
}

// ---------------------------------------------------------------------------
// Workflow
// ---------------------------------------------------------------------------

workflow {

    log.info """
    ================================================================
     EPICARD ONT 16S preprocessing
    ----------------------------------------------------------------
     manifest      : ${params.manifest}
     input_dir     : ${params.input_dir}
     merge chunks  : ${params.merge_barcode_bams}
     reference db  : ${params.ref_db}
     outdir        : ${params.outdir}
     filter        : len ${params.min_len}-${params.max_len} bp, Q>=${params.qscore}
     min reads     : ${params.min_reads} after filtering (fewer -> sample excluded)
     max_cpus/mem  : ${params.max_cpus} / ${params.max_memory}
    ================================================================
    """.stripIndent()

    // Samples with fewer reads than this after NanoFilt are flagged and excluded downstream
    if( !(params.min_reads.toString().trim() ==~ /\d+/) || asCount(params.min_reads) < 1 )
        error "params.min_reads must be a whole number >= 1 (got ${params.min_reads}): tools after NanoFilt cannot handle a sample with no reads"
    def minReads = asCount(params.min_reads)

    // 'move' would take outputs out of the work dir while later steps (and -resume) still need them
    def publishModes = [ 'copy', 'copyNoFollow', 'link', 'rellink', 'symlink' ]
    if( !(params.publish_mode in publishModes) )
        error "params.publish_mode must be one of ${publishModes.join(', ')} (got '${params.publish_mode}'): 'move' is not supported, as most outputs are read again by later steps and by -resume"

    // Reference database is reused by every sample -> value channel
    ch_db = Channel.value( file(params.ref_db, checkIfExists: true) )

    // One entry per manifest row: [ meta, [bam(s)] ]. The manifest is read up front
    // so that a bad row stops the run before any task starts.
    def samples = file(params.manifest, checkIfExists: true)
        .splitCsv(header: true)
        .collect { row -> manifestEntry(row) }

    // Sample ids must be unique: output file names, the MultiQC report and the
    // QIIME 2 manifest are all keyed by id
    def dupIds = samples.countBy { s -> s[0].id }.findAll { _id, n -> n > 1 }.keySet()
    if( dupIds )
        error "Duplicate sample id(s) in ${params.manifest}: ${dupIds.join(', ')} -- give every row a unique id (e.g. a suffix for a re-sequenced sample)"

    ch_samples = Channel.fromList(samples)

    // BAM -> FASTQ
    SAMTOOLS_FASTQ( ch_samples )

    // Length + quality filtering; also reports reads in / reads kept per sample
    NANOFILT( SAMTOOLS_FASTQ.out.fastq )

    // QC on the unaligned BAM(s). NanoPlot fails on input without reads, so a
    // sample whose BAM holds none skips it (it is flagged FAIL below).
    ch_raw_qc = ch_samples
        .join( NANOFILT.out.fastq.map { meta, _fq, nin, _nkept -> tuple(meta, asCount(nin)) } )
        .filter { _meta, _bams, nin -> nin > 0 }
        .map { meta, bams, _nin -> tuple(meta, bams) }
    NANOPLOT_RAW( ch_raw_qc )

    // Gate: a sample left with fewer than min_reads reads (e.g. none at all) does
    // not pass. It skips every later step (NanoPlot on filtered reads, vsearch
    // orient, QIIME 2 manifest) and is flagged in the log, in the status table
    // and in the MultiQC report.
    ch_gate = NANOFILT.out.fastq
        .branch { meta, fq, nin, nkept ->
            pass: asCount(nkept) >= minReads
                return tuple(meta, fq)
            fail: true
                return tuple(meta, asCount(nin), asCount(nkept))
        }

    ch_gate.fail.subscribe { meta, nin, nkept ->
        log.warn "Sample ${meta.id} (${meta.run}/${meta.barcode}) FAILED NanoFilt: ${nkept} of ${nin} reads kept (min_reads = ${minReads}) -> excluded from all further steps"
    }
    ch_gate.pass.count().subscribe { n ->
        if( n == 0 )
            log.warn "No sample passed NanoFilt (min_reads = ${minReads}): nothing to orient, qiime2-manifest.tsv lists no samples"
    }

    // One row per sample, PASS or FAIL -> results/QC/filter_status.tsv
    ch_status_rows = NANOFILT.out.fastq
        .map { meta, _fq, nin, nkept ->
            def status = asCount(nkept) >= minReads ? 'PASS' : 'FAIL'
            [ meta.id, meta.barcode, meta.run, asCount(nin), asCount(nkept), status ].join('\t')
        }
        .collectFile(name: 'filter_status.rows.tsv', newLine: true, sort: true)
    WRITE_FILTER_STATUS( ch_status_rows )

    // QC on the filtered reads
    NANOPLOT_FILT( ch_gate.pass )

    // Strand orientation against SILVA
    VSEARCH_ORIENT( ch_gate.pass, ch_db )

    // Aggregate both NanoPlot passes (+ the pass/fail flags) into one report
    ch_nanostats = NANOPLOT_RAW.out.stats
                        .mix( NANOPLOT_FILT.out.stats )
                        .collect()
    MULTIQC( ch_nanostats, WRITE_FILTER_STATUS.out )

    // Convenience: QIIME 2 SingleEndFastqManifestPhred33V2 for the oriented reads
    ch_rows = VSEARCH_ORIENT.out.oriented
        .map { meta, fq ->
            def abs = file("${params.outdir}/oriented/${meta.run}/${meta.barcode}/${fq.name}").toAbsolutePath()
            "${meta.id}\t${abs}"
        }
        .collectFile(name: 'qiime2-manifest.rows.tsv', newLine: true, sort: true)
        .ifEmpty( [] )   // no sample passed -> header-only manifest, replacing any older one in outdir
    WRITE_QIIME_MANIFEST( ch_rows )
}
