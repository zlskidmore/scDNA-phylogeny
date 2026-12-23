process ASSIGN_VARIANTS {
    tag "$donor"
    container params.sequoia_image
    publishDir "${params.outdir}/sequoia", mode: 'copy', overwrite: true

    input:
    val donor
    path 'tree.nwk'
    path 'bulk.tsv'
    path 'presence'
    path 'assign_variants.R'

    output:
    path 'variant_assignment', emit: assignments

    script:
    """
    Rscript --vanilla assign_variants.R tree.nwk bulk.tsv presence variant_assignment ${params.historical_cell_names ? 'true' : 'false'}
    """
}
