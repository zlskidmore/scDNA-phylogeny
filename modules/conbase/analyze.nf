process CONBASE_ANALYZE {
    tag "${donor_id}"
    publishDir "${params.outdir}/conbase", mode: 'copy', overwrite: true, saveAs: { name ->
        def folder = task.process.tokenize(':').last().startsWith('HET_') ? 'het' : 'calls'
        if (task.ext.curated && !name.endsWith('.tsv')) return null
        "${folder}/${file(name).name}"
    }

    input:
    tuple val(donor_id), path('stats.json')
    tuple val(config_donor), path(configured)

    output:
    tuple val(donor_id), path('results/single_cell_mutations.tsv'), emit: mutations
    tuple val(donor_id), path('results/single_cell_mutations.html'), emit: html
    tuple val(donor_id), path('results/single_cell_mutations.pdf'), emit: pdf

    script:
    if (donor_id != config_donor) {
        error 'Conbase statistics and configuration must belong to the same donor'
    }
    """
    mkdir -p results run/conbase
    cp -RL "${configured}/bin" "${configured}/data" run/conbase/
    cd run
    python3 - <<'PY'
    import json
    import sys
    sys.path.insert(0, 'conbase/bin')
    from Params import trees

    with open('../stats.json') as stream:
        cells = json.loads(stream.readline())['samples']
    for group in ('tree1', 'all'):
        if trees[group]['samples'] != cells:
            sys.exit('Conbase JSON sample order differs from Params.py group ' + group)
    PY
    python3 conbase/bin/Main.py --analyze ../stats.json single_cell_mutations
    python3 - <<'PY'
    import csv, json
    with open('../stats.json') as stream:
        expected = json.loads(stream.readline())['samples']
    with open('../results/single_cell_mutations.tsv') as stream:
        observed = [x[:-3] for x in next(csv.reader(stream, delimiter='\\t')) if x.endswith(':DP')]
    if sorted(observed) != sorted(expected):
        raise SystemExit('Conbase TSV cell IDs differ from configured samples')
    PY
    """
}
