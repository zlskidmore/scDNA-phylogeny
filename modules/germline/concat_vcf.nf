process GERMLINE_CONCAT_VCF {
    tag "${donor_id}"
    publishDir "${params.outdir}/germline", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(donor_id), path(vcfs), path(indexes)

    output:
    tuple val(donor_id), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi"), emit: normal
    path "${prefix}.stats.tsv", emit: stats

    script:
    prefix = "${donor_id}_normal"
    """
    bcftools concat --threads ${task.cpus - 1} -Oz -o "${prefix}.vcf.gz" ${vcfs.join(' ')}
    bcftools index -t "${prefix}.vcf.gz"
    bcftools index -s "${prefix}.vcf.gz" > "${prefix}.stats.tsv"
    """
}
