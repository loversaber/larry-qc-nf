def asList(x) { x instanceof List ? x : [x] }

process EXTRACT {
    tag "$sample"
    label 'process_extract'
    publishDir "${params.outdir}/extract", mode: params.publish_mode, pattern: '*.{json,parquet}'

    input:
    tuple val(sample), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')

    output:
    tuple val(sample), path("${sample}.counts.parquet"), emit: counts
    path "${sample}.extract.json",                       emit: stats
    path 'versions.yml',                                 emit: versions

    script:
    def trim = params.trim_r1 ? '--trim-r1' : ''
    """
    larryqc extract --sample ${sample} --r1 ${asList(r1).join(' ')} --r2 ${asList(r2).join(' ')} --cores ${task.cpus} \\
        --left-flank ${params.left_flank} --right-flank ${params.right_flank} \\
        --pattern ${params.pattern} --min-overlap ${params.min_overlap} ${trim}
    cat <<-END > versions.yml
    "${task.process}":
        larryqc: \$(larryqc --version | cut -d' ' -f2)
        cutadapt: \$(cutadapt --version)
    END
    """
}

process FILTER {
    tag "$sample"
    label 'process_filter'
    publishDir "${params.outdir}/filter", mode: params.publish_mode

    input:
    tuple val(sample), path(counts)

    output:
    tuple val(sample), path("${sample}.barcodes_per_cell.tsv"), emit: cells
    path "${sample}.umis.tsv.gz",                               emit: umis
    path "${sample}.filter.json",                               emit: stats

    script:
    """
    larryqc filter --sample ${sample} --counts ${counts} \\
        --min-reads ${params.min_reads} --min-distance ${params.min_distance} \\
        --min-umis ${params.min_umis} --min-fraction ${params.min_fraction}
    """
}

process CLONES {
    tag "$group"
    label 'process_small'
    publishDir "${params.outdir}/clones", mode: params.publish_mode

    input:
    tuple val(group), val(samples), val(prefixes), path(tables, stageAs: 'tables/*'), path(cells, stageAs: 'cells?/*')

    output:
    tuple val(group), path("${group}.cells.tsv"), emit: cells
    path "${group}.clone_matrix.tsv"
    path "${group}.clone_sizes.tsv"
    path "${group}.clones.json"

    script:
    // the cell list of a sample is a placeholder file when the samplesheet has none
    def lists = asList(cells).collect { it.name == 'NO_CELLS' ? 'NA' : it.toString() }.join(' ')
    """
    larryqc clones --group ${group} --samples ${samples.join(' ')} --tables ${asList(tables).join(' ')} \\
        --prefixes ${prefixes.join(' ')} --cells ${lists}
    """
}

process ANNOTATE {
    tag "$group"
    label 'process_annotate'
    publishDir "${params.outdir}/annotated", mode: params.publish_mode

    input:
    tuple val(group), val(samples), val(prefixes), path(gex, stageAs: 'gex?/*'), path(cells)

    output:
    path "${group}.h5ad"

    script:
    """
    larryqc annotate --group ${group} --samples ${samples.join(' ')} --prefixes ${prefixes.join(' ')} \\
        --gex ${asList(gex).join(' ')} --cells-table ${cells}
    """
}

process REPORT {
    label 'process_small'
    publishDir "${params.outdir}/report", mode: params.publish_mode

    input:
    path extract, stageAs: 'extract/*'
    path filter, stageAs: 'filter/*'
    path clones, stageAs: 'clones/*'
    path versions, stageAs: 'versions/*'

    output:
    path 'larry_qc_report.html'
    path 'larry_qc_summary.tsv'

    script:
    def ext = extract ? "--extract ${asList(extract).join(' ')}" : ''
    """
    larryqc report ${ext} --filter ${asList(filter).join(' ')} --clones ${asList(clones).join(' ')} \\
        --versions ${asList(versions).join(' ')} --title "${params.title}"
    """
}
