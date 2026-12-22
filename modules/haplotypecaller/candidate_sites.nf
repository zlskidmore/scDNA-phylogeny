process HC_CANDIDATE_SITES {
    tag "$donor"
    publishDir "${params.outdir}/haplotypecaller/master_table", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    val donor
    path vcf
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.hc_candidates.tsv", emit: candidates
    path "${donor}.hc_sites.tsv", emit: sites

    script:
    """
    PYTHONPATH=helpers python3 -B "helpers/hc_candidate_sites.py" --vcf "${vcf}" \\
        --out "${donor}.hc_candidates.tsv" --sites "${donor}.hc_sites.tsv"
    """
}
