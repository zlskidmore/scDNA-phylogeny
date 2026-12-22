process GERMLINE_INTERSECT_DBSNP {
    tag "${donor_id}"
    publishDir "${params.outdir}/germline", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(donor_id), path(hets), path(hets_tbi)
    tuple path(dbsnp), path(dbsnp_tbi)

    output:
    tuple val(donor_id), path("${sites_tsv}"), emit: sites

    script:
    sites_tsv = "${donor_id}.germline_sites.tsv"
    """
    # 0002.vcf contains shared records from the first input (the donor).
    bcftools isec -p intersection "${hets}" "${dbsnp}"
    printf 'CHROM\\tPOS\\tREF\\tALT\\n' > "${sites_tsv}"
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' intersection/0002.vcf >> "${sites_tsv}"
    """
}
