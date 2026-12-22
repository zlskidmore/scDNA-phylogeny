process COUNT_INTERVALS {
    tag "$label"
    input:
    tuple val(label), path(sites)
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple val(label), path('targets.*'), path('positions.tsv')
    script:
    def bulk = label in ['hc_bulk', 'hc_mt9']
    def mt9 = label == 'hc_mt9' ? '--mt9' : ''
    """
    python3 -B "helpers/count_intervals.py" "${sites}" ${bulk ? '--one-based' : ''} ${mt9}
    if [[ ! -s positions.tsv ]]; then
        echo "No sites for ${label}. Keeping header-only count tables." >&2
    fi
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
    # An empty interval file must never trigger a whole-genome count.
    if [[ ! -s "${positions}" ]]; then
        : > "${meta.cell_id}.brc"
        exit 0
    fi
    /bin/bam-readcount -w1 -f "${fasta}" -l "${bed}" "${bam}" > "${meta.cell_id}.brc"
    """
}

process COUNT_TABLES {
    tag "$label"
    publishDir "${params.outdir}/counts", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }
    input:
    tuple val(label), path(bed), path(positions), path(brcs, stageAs: 'raw/*')
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple val(label), path("${label}")
    script:
    """
    python3 -B "helpers/sam_brc_to_table.py" "${positions}" raw "${label}" ${label == 'hc_bulk' ? '--bulk-order' : ''}
    """
}
