process GERMLINE_FILTER_VARIANTS {
    tag "${donor_id}"
    publishDir "${params.outdir}/germline", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(donor_id), path(vcf), path(tbi)

    output:
    tuple val(donor_id), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi"), emit: snps
    tuple val(donor_id), path("${prefix}.filtered.vcf.gz"), path("${prefix}.filtered.vcf.gz.tbi"), emit: filtered

    script:
    prefix = "${donor_id}_normal.snps"
    """
    /gatk/gatk --java-options "-Xmx28g" SelectVariants \\
        -V "${vcf}" \\
        -select-type SNP \\
        -O "${prefix}.vcf.gz"

    /gatk/gatk --java-options "-Xmx28g" VariantFiltration \\
        -V "${prefix}.vcf.gz" \\
        -filter "QD < 2.0" --filter-name "QD2" \\
        -filter "QUAL < 30.0" --filter-name "QUAL30" \\
        -filter "SOR > 3.0" --filter-name "SOR3" \\
        -filter "FS > 60.0" --filter-name "FS60" \\
        -filter "MQ < 40.0" --filter-name "MQ40" \\
        -filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \\
        -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \\
        -O "${prefix}.filtered.vcf.gz"
    """
}
