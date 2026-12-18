process GERMLINE_HAPLOTYPECALLER {
    tag "${donor_id}:${chromosome}"
    publishDir "${params.outdir}/germline", mode: 'copy'

    input:
    tuple val(donor_id), path(cram), path(crai)
    tuple path(fasta), path(fai), path(dict)
    val chromosome

    output:
    tuple val(donor_id), val(chromosome), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi")

    script:
    prefix = "${donor_id}.${chromosome}.hc"
    """
    /gatk/gatk --java-options "-Xmx6g" HaplotypeCaller \\
        -R "${fasta}" -I "${cram}" -L "${chromosome}" \\
        -O "${prefix}.vcf.gz" --native-pair-hmm-threads ${task.cpus}
    """
}
