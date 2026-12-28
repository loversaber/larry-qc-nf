#!/usr/bin/env nextflow
/*
 * larry-qc-nf: LARRY barcode QC and clone calling for 10x single-cell data
 *   EXTRACT   per sample  FASTQ (all lanes) -> reads per (cell, barcode, UMI)
 *   FILTER    per sample  read, Hamming, UMI and dominance filters -> barcodes per cell
 *   CLONES    per group   cells with the same barcode set are one clone, across all samples of the group
 *   REPORT    per run     HTML report and summary table
 */
nextflow.enable.dsl = 2

include { EXTRACT; FILTER; CLONES; REPORT } from './modules/local/larryqc'

def blank(v) { v == null || v.toString().trim() == '' }

def readSamplesheet(path) {
    def rows = Channel.fromPath(path, checkIfExists: true).splitCsv(header: true, strip: true)
    return rows.map { row ->
        if (blank(row.sample) || blank(row.group)) error "Every row of ${path} needs 'sample' and 'group'"
        if (!(row.sample ==~ /[A-Za-z0-9._-]+/)) error "Sample name '${row.sample}' may only contain letters, digits, '.', '_' and '-'"
        ['prefix', 'clone_prefix'].each { k ->
            if (!blank(row[k]) && !(row[k] ==~ /[A-Za-z0-9._+-]+/)) error "${k} '${row[k]}' may only contain letters, digits, '.', '_', '+' and '-'"
        }
        def hasFastq = !blank(row.fastq_1) && !blank(row.fastq_2)
        if (!hasFastq && blank(row.counts)) error "Sample ${row.sample}: give fastq_1 and fastq_2, or counts"
        [
            sample : row.sample,
            group  : row.group,
            prefix : blank(row.prefix) ? row.sample : row.prefix,
            clone_prefix : blank(row.clone_prefix) ? row.group : row.clone_prefix,
            timepoint : blank(row.timepoint) ? 'NA' : row.timepoint,
            r1     : hasFastq ? file(row.fastq_1, checkIfExists: true) : null,
            r2     : hasFastq ? file(row.fastq_2, checkIfExists: true) : null,
            counts : blank(row.counts) ? null : file(row.counts, checkIfExists: true),
            cells  : blank(row.cells) ? null : file(row.cells, checkIfExists: true),
        ]
    }
    // several rows of one sample are its lanes
    .map { r -> [r.sample, r] }
    .groupTuple()
    .map { sample, rs ->
        def first = rs[0]
        ['group', 'prefix', 'clone_prefix', 'timepoint', 'cells', 'counts'].each { k ->
            if (rs.collect { it[k]?.toString() }.unique().size() > 1) error "Sample ${sample}: rows differ in '${k}'"
        }
        first + [r1: rs.collect { it.r1 }.findAll { it }, r2: rs.collect { it.r2 }.findAll { it }]
    }
    // names of cells and clones must be unique in the run
    .toList()
    .flatMap { all ->
        all.countBy { it.prefix }.each { p, n -> if (n > 1) error "${n} samples have the prefix '${p}': their cell names would clash" }
        all.groupBy { it.group }.each { g, rs ->
            if (rs.collect { it.clone_prefix }.unique().size() > 1) error "Group ${g}: samples differ in 'clone_prefix'"
        }
        all.groupBy { it.clone_prefix }.each { p, rs ->
            if (rs.collect { it.group }.unique().size() > 1) error "Two groups have the clone_prefix '${p}': their clone names would clash"
        }
        all
    }
}

workflow {
    if (!params.input) error "Give a samplesheet with --input (see README.md)"
    def noCells = file("${projectDir}/assets/NO_CELLS", checkIfExists: true)

    samples = readSamplesheet(params.input)

    fromReads = samples.filter { it.counts == null }.map { s -> [s.sample, s.r1, s.r2] }
    EXTRACT(fromReads)
    counts = EXTRACT.out.counts.mix(samples.filter { it.counts != null }.map { s -> [s.sample, s.counts] })

    FILTER(counts)

    info = samples.map { s -> [s.sample, s] }
    perGroup = FILTER.out.cells.join(info, failOnMismatch: true)
        .map { sample, table, s -> [s.group, s.clone_prefix, sample, s.prefix, s.timepoint, table, s.cells ?: noCells] }
        .groupTuple(by: [0, 1])
        .map { group, clonePrefix, names, prefixes, times, tables, cells ->
            def z = [names, prefixes, times, tables, cells].transpose().sort { it[0] }
            [group, clonePrefix, z.collect { it[0] }, z.collect { it[1] }, z.collect { it[2] }, z.collect { it[3] }, z.collect { it[4] }]
        }
    CLONES(perGroup)
    CLONES.out.obs.collectFile(name: 'clone_obs.tsv', storeDir: "${params.outdir}/clones", keepHeader: true, sort: { it.name })

    REPORT(
        EXTRACT.out.stats.collect().ifEmpty([]),
        FILTER.out.stats.collect(),
        CLONES.out.cells.map { group, cells -> cells }.collect(),
        EXTRACT.out.versions.first().ifEmpty([])
    )
}
