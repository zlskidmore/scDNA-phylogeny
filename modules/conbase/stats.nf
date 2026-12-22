process CONBASE_STATS {
    tag "${donor_id}"
    publishDir "${params.outdir}/conbase", mode: 'copy', overwrite: true, saveAs: { name ->
        def folder = task.process.tokenize(':').last().startsWith('HET_') ? 'het' : 'calls'
        "${folder}/${file(name).name}"
    }

    input:
    tuple val(donor_id), path(configured), path(manifest), path(names)
    tuple val(cell_donor), val(metadata), path(bams, stageAs: 'run/bams/cell????.bam'), path(bais, stageAs: 'run/bams/cell????.bam.bai')
    tuple val(normal_id), path('run/bams/normal.bam'), path('run/bams/normal.bam.bai')
    tuple val(site_donor), path('germline_sites.tsv')
    tuple path('reference.fa'), path('reference.fa.fai')

    output:
    tuple val(donor_id), path('results/single_cell_mutations.json'), emit: stats

    script:
    if (donor_id != cell_donor || donor_id != site_donor || normal_id != "${donor_id}_normal") {
        error 'Conbase inputs must belong to the same donor'
    }
    """
    mkdir -p results run/.conbase
    cp -RL "${configured}/." run/conbase
    grep -q '^chr' germline_sites.tsv
    diff <(tail -n +3 "${manifest}" | cut -f1) "${names}"
    cd run
    while read -r label bam; do
        if [[ "\$label" != NAME ]]; then
            test -s "\$bam" && test -s "\$bam.bai" || exit 1
        fi
    done < "../${manifest}"

    python3 conbase/bin/Main.py --stats ../germline_sites.tsv "../${manifest}" \\
        ../reference.fa ${task.cpus} single_cell_mutations
    test -s ../results/single_cell_mutations.json
    """
}
