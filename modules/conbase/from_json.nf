process CONBASE_FROM_JSON {
    tag "${donor_id}"

    input:
    tuple val(donor_id), path('stats.json')
    path(assets, stageAs: 'assets/*')
    path 'prepare_conbase.py'

    output:
    tuple val(donor_id), path('conbase'), emit: configured

    script:
    """
    python3 prepare_conbase.py --stats stats.json
    """
}
