process SCAN2_RESCUE {
    tag "$donor"
    publishDir "${params.outdir}/scan2", mode: 'copy', overwrite: true, saveAs: { n -> file(n).name }
    input:
    val donor
    path objects, stageAs: 'objects/cell????/scan2_object.rda'
    val labels
    output:
    path 'rescue/rescued_muts.txt', emit: rescued
    script:
    """
    export OPENBLAS_NUM_THREADS=1
    for dir in /miniconda3/bin /miniconda3/envs/scan2/bin /opt/conda/envs/scan2/bin /opt/conda/bin; do
        if [[ -x "\$dir/python" && -f "\$dir/scan2" ]]; then export PATH="\$dir:\$PATH"; break; fi
    done
    scan=(python "\$(command -v scan2)" -d rescue)
    samples=(${labels.join(' ')})
    args=()
    i=0
    for obj in objects/*/scan2_object.rda; do
        test -s "\$obj"
        args+=(--scan2-object "\${samples[i]}" "\$PWD/\$obj")
        i=\$((i+1))
    done
    test "\$i" -eq ${labels.size()}
    "\${scan[@]}" init
    "\${scan[@]}" config --verbose --analysis rescue --rescue-target-fdr 0.01 "\${args[@]}"
    "\${scan[@]}" validate
    "\${scan[@]}" rescue
    test -s rescue/rescued_muts.txt
    """
}

process SCAN2_SITES {
    publishDir "${params.outdir}/scan2", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }
    input:
    path rescued
    path(helpers, stageAs: 'helpers/*')

    output:
    path 'scan2.no_indels.refalt.list', emit: sites
    path 'scan2.1based.intervals.list', emit: intervals
    script:
    """
    python3 -B "helpers/sam_extract_scan2_wrescue_sites.py" --rescued-muts "${rescued}" --out-prefix scan2 --primary-only
    """
}

process SCAN2_NORMALIZE {
    publishDir "${params.outdir}/scan2", mode: 'copy', overwrite: true, saveAs: { n ->
        task.ext.curated && (n == 'var_presence.tsv') ? null : n
    }
    input:
    val donor
    path sites
    path 'counts'
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.scan2.normalized.tsv", emit: calls
    path 'var_presence.tsv'
    script:
    """
    python3 -B "helpers/sam_counts_to_var_presence.py" . "${sites}" counts/*.counts -c 6 -a 3
    python3 -B "helpers/sam_var_presence_to_consensus_tsv.py" --var-presence var_presence.tsv \\
        --out ${donor}.scan2.normalized.tsv ${params.historical_cell_names ? '--historical-cell-names' : ''} --caller scan2 --primary-only --snv-only
    """
}
