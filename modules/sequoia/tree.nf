process SEQUOIA_TREE {
    tag "$donor"
    publishDir "${params.outdir}/sequoia", mode: 'copy'

    input:
    val donor
    tuple path(nr), path(nv)
    path 'build_phylogeny.R'
    path 'tools/mpboot'
    val r_libs

    output:
    path 'phylogeny', emit: tree

    script:
    prefix = "${donor}_fresh_3callers_nobulk"
    """
    set +u
    source /etc/profile >/dev/null || true
    module load R/4.4.2-gfbf-2024a R-bundle-CRAN/2024.11-foss-2024a
    export R_LIBS="${r_libs}" OPENBLAS_NUM_THREADS=1
    python3 "${projectDir}/bin/check_depths.py" "${nr}" "${nv}"
    Rscript -e 'pkgs <- c("optparse","ape","seqinr","ggplot2","stringr","data.table","tidyr","dplyr","VGAM","MASS","devtools","Rsamtools","GenomicRanges","treemut","BiocManager"); for (p in pkgs) loadNamespace(p)'
    mkdir phylogeny
    Rscript build_phylogeny.R -o phylogeny/ -i "${prefix}" -r "${nr}" -v "${nv}" \\
        --mpboot_path="\$PWD/tools/" --min_cov=5 --germline_cutoff=1
    for file in phylogeny/${prefix}_snv_{NR_filtered_all.txt,NV_filtered_all.txt,assigned_to_branches.txt,for_MPBoot.fa.treefile,tree_with_branch_length.pdf,tree_with_equal_branch_length.pdf}; do
        test -s "\$file"
    done
    """
}
