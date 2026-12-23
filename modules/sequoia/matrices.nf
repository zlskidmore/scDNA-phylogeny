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
    // Exclusion uses two site tables. Inclusion uses a site table and cell counts.
    tuple path('bulk.tsv'), path('bulk_evidence')
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple path("input/${prefix}_totaldepth.tsv"), path("input/${prefix}_variantdepth.tsv"), emit: matrices
    path 'dimensions.txt'

    script:
    prefix = params.phylogeny_mode
    def labels = prefix == 'allcallers' ? 'conbase_het hc scan2_wrescue bulk' : 'conbase_het hc scan2_wrescue'
    def options = prefix == 'exclude_bulk' ? '--bulk-totaldepth bulk.tsv --bulk-variantdepth bulk_evidence' : ''
    """
    for label in ${labels}; do
        counts="\${label}_counts"
        if [[ "\$label" == bulk ]]; then counts=bulk_evidence; fi
        python3 -B "helpers/build_sequoia_nr_nv_from_counts.py" \\
            ${params.historical_cell_names ? '--historical-cell-names' : ''} --variants "\$label.tsv" --counts-dir "\$counts" \\
            --raw-totaldepth "raw/\${label}_totaldepth.tsv" --raw-variantdepth "raw/\${label}_variantdepth.tsv" \\
            --sequoia-totaldepth "input/\${label}_totaldepth.tsv" --sequoia-variantdepth "input/\${label}_variantdepth.tsv"
    done
    python3 -B "helpers/merge_and_exclude_sequoia_inputs.py" --work-dir . \\
        --mode ${prefix} --labels ${labels} ${options}
    python3 -B "helpers/check_depths.py" raw/${prefix}_{totaldepth,variantdepth}.tsv --output-dir input > dimensions.txt
    """
}
