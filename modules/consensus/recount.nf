process COUNT_INTERVALS {
    tag "$label"
    input:
    tuple val(label), path(sites)
    output:
    tuple val(label), path('targets.*'), path('positions.tsv')
    script:
    def bulk = label == 'hc_bulk'
    """
    python3 "${projectDir}/bin/count_intervals.py" "${sites}" ${bulk ? '--one-based' : ''}
    test -s ${bulk ? 'targets.list' : 'targets.bed'}
    """
}

process BAM_READCOUNT {
    tag "${label}:${meta.cell_id}"
    input:
    tuple val(label), path(bed), path(positions), val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)
    output:
    tuple val(label), path("${meta.cell_id}.brc")
    script:
    """
    /bin/bam-readcount -w1 -f "${fasta}" -l "${bed}" "${bam}" > "${meta.cell_id}.brc"
    """
}

process COUNT_TABLES {
    tag "$label"
    publishDir "${params.outdir}/counts", mode: 'copy'
    input:
    tuple val(label), path(bed), path(positions), path(brcs, stageAs: 'raw/*')
    output:
    tuple val(label), path("${label}")
    script:
    """
    python3 "${projectDir}/bin/sam_brc_to_table.py" "${positions}" raw "${label}" ${label == 'hc_bulk' ? '--bulk-order' : ''}
    """
}
