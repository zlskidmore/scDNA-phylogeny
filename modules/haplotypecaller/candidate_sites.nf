process HC_CANDIDATE_SITES {
    tag "$donor"
    publishDir "${params.outdir}/haplotypecaller/master_table", mode: 'copy'

    input:
    val donor
    path vcf

    output:
    path "${donor}.hc_candidates.tsv", emit: candidates
    path "${donor}.hc_sites.tsv", emit: sites

    script:
    """
    python3 "${projectDir}/bin/hc_candidate_sites.py" --vcf "${vcf}" \\
        --out "${donor}.hc_candidates.tsv" --sites "${donor}.hc_sites.tsv"
    """
}
