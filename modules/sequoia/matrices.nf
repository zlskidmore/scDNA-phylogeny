process BUILD_DEPTHS {
    tag "$donor"
    publishDir "${params.outdir}/sequoia", mode: 'copy', overwrite: true, saveAs: { n ->
        task.ext.curated && (n == 'dimensions.txt') ? null : n
    }

    input:
    val donor
    tuple path('conbase_het.tsv'), path('conbase_het_counts')
    tuple path('hc.tsv'), path('hc_counts')
    tuple path('scan2_wrescue.tsv'), path('scan2_wrescue_counts')
    tuple path('bulk_nr.tsv'), path('bulk_nv.tsv')
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple path('input/3callersnobulk_totaldepth.tsv'), path('input/3callersnobulk_variantdepth.tsv'), emit: matrices
    path 'dimensions.txt'

    script:
    """
    for label in conbase_het hc scan2_wrescue; do
        python3 -B "helpers/build_sequoia_nr_nv_from_counts.py" \\
            ${params.historical_cell_names ? '--historical-cell-names' : ''} --variants "\$label.tsv" --counts-dir "\${label}_counts" \\
            --raw-totaldepth "raw/\${label}_totaldepth.tsv" --raw-variantdepth "raw/\${label}_variantdepth.tsv" \\
            --sequoia-totaldepth "input/\${label}_totaldepth.tsv" --sequoia-variantdepth "input/\${label}_variantdepth.tsv"
    done
    python3 -B "helpers/merge_and_exclude_sequoia_inputs.py" --work-dir . \\
        --labels conbase_het hc scan2_wrescue --bulk-totaldepth bulk_nr.tsv --bulk-variantdepth bulk_nv.tsv
    python3 -B "helpers/check_depths.py" input/3callersnobulk_{totaldepth,variantdepth}.tsv > dimensions.txt
    """
}
