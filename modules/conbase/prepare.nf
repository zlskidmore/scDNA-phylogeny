process CONBASE_PREPARE {
    tag "${donor_id}"
    publishDir "${params.outdir}/conbase/preparation", mode: 'copy', overwrite: true, pattern: '*.{tsv,txt,py}', saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(donor_id), val(metadata), path(bams, stageAs: 'bams/cell????.bam'), path(bais, stageAs: 'bams/cell????.bam.bai')
    tuple val(normal_id), path('bams/normal.bam'), path('bams/normal.bam.bai')
    path(assets, stageAs: 'assets/*')
    path 'prepare_conbase.py'

    output:
    tuple val(donor_id), path('conbase'), path('bam_path_file.run.tsv'), path('cell_names.txt'), emit: prepared
    path 'Params.py', emit: params_file

    script:
    ids = metadata.collect { cellMeta -> cellMeta.cell_id }.join(' ')
    """
    python3 prepare_conbase.py ${ids}
    """
}
