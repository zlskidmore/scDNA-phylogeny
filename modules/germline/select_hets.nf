process GERMLINE_SELECT_HETS {
    tag "${donor_id}"
    publishDir "${params.outdir}/germline", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(donor_id), path(vcf), path(tbi)

    output:
    tuple val(donor_id), path("${hets_vcf}"), path("${hets_vcf}.tbi"), emit: hets

    script:
    normal = params.normal_sample ?: "${donor_id}_normal"
    if (!(normal ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) error 'Invalid normal sample ID'
    hets_vcf = "${donor_id}_normal.snps.het.vcf.gz"
    """
    java -Xmx28g -jar /gatk/gatk-package-4.5.0.0-local.jar SelectVariants \\
        -V "${vcf}" \\
        -select-type SNP \\
        -select 'vc.getGenotype("${normal}").isHet()' \\
        -O "${hets_vcf}"
    """
}
