process SC_HAPLOTYPECALLER {
    tag "${meta.donor_id}:${meta.cell_id}"
    publishDir "${params.outdir}/haplotypecaller/gvcf", mode: 'copy'
    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai), path(dict)
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple val(meta), path("${meta.cell_id}.hc.g.vcf.gz"), path("${meta.cell_id}.hc.g.vcf.gz.tbi"), emit: gvcf
    script:
    """
    java -Xms4g -Xmx24g -jar /gatk/gatk-package-4.6.1.0-local.jar HaplotypeCaller \\
        -R "${fasta}" -I "${bam}" -O "${meta.cell_id}.hc.g.vcf.gz" -ERC GVCF --minimum-mapping-quality 20
    java -Xms1g -Xmx4g -jar /gatk/gatk-package-4.6.1.0-local.jar IndexFeatureFile -I "${meta.cell_id}.hc.g.vcf.gz"
    test -s "${meta.cell_id}.hc.g.vcf.gz.tbi"
    bash "helpers/check_gvcf.sh" "${meta.cell_id}.hc.g.vcf.gz" "${meta.sample_id}"
    """
}
