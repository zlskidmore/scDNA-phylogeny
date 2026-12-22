process GERMLINE_HAPLOTYPECALLER {
    tag "${donor_id}:${chromosome}"
    publishDir "${params.outdir}/germline", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(donor_id), path(alignment), path(index)
    tuple path(fasta), path(fai), path(dict)
    val chromosome

    output:
    tuple val(donor_id), val(chromosome), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi")

    script:
    prefix = "${donor_id}.${chromosome}.hc"
    """
    /gatk/gatk --java-options "-Xmx\${HC_HEAP:-6g}" HaplotypeCaller \\
        -R "${fasta}" -I "${alignment}" -L "${chromosome}" \\
        -O "${prefix}.vcf.gz" --native-pair-hmm-threads ${task.cpus}
    """
}
