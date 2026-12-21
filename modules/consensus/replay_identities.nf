process REPLAY_IDENTITIES {
    tag "$donor"
    input:
    val donor
    path vcf
    path 'stats.json'
    path 'counts'
    path(sheet, stageAs: 'cells.csv')
    path(helpers, stageAs: 'helpers/*')

    output:
    path 'sample_map.txt'

    script:
    """
    PYTHONPATH="\$PWD/helpers" python3 -B helpers/replay_identities.py "${donor}" "${vcf}" ${params.historical_cell_names ? 'true' : 'false'} > sample_map.txt
    """
}
