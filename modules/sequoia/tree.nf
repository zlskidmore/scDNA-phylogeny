process SEQUOIA_TREE {
    tag "$donor"
    container params.sequoia_image
    publishDir "${params.outdir}/sequoia", mode: 'copy', overwrite: true

    input:
    val donor
    tuple path(nr), path(nv)
    path 'check_depths.py'

    output:
    path 'phylogeny', emit: tree

    script:
    prefix = "${donor}_fresh_${params.phylogeny_mode}"
    """
    export OPENBLAS_NUM_THREADS=1
    python3 check_depths.py "${nr}" "${nv}" --sequoia --output-dir selected
    command -v mpboot >/dev/null
    mkdir phylogeny
    build_phylogeny.R -o phylogeny/ -i "${prefix}" -r "selected/${nr}" -v "selected/${nv}" \\
        --min_cov=5 --germline_cutoff=1 --min_clonal_mut=20
    for file in phylogeny/${prefix}_snv_{NR_filtered_all.txt,NV_filtered_all.txt,assigned_to_branches.txt,for_MPBoot.fa.treefile,tree_with_branch_length.pdf,tree_with_equal_branch_length.pdf}; do
        test -s "\$file"
    done
    """
}
