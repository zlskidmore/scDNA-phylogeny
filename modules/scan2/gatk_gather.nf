process SCAN2_GATK_GATHER {
    tag "MQ${mq}"
    container params.scan2_image
    publishDir "${params.outdir}/scan2/${params.scan2_chunk != null ? 'validation/chunk' + params.scan2_chunk : 'gatk'}", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(mq), path(vcfs), path(indexes)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(mq), path("hc_raw.mmq${mq}.vcf"), path("hc_raw.mmq${mq}.vcf.idx")

    script:
    def inputs = (vcfs instanceof List ? vcfs : [vcfs]).collect { inputFile -> "-I '${inputFile}'" }.join(' ')
    """
    export PATH="/miniconda3/envs/scan2/bin:\$PATH" OPENBLAS_NUM_THREADS=1
    unset JAVA_HOME
    gatk GatherVcfs --java-options '-Xmx3G -Xms3G' ${inputs} \\
        -R "${fasta}" -O hc_raw.mmq${mq}.vcf
    test -s hc_raw.mmq${mq}.vcf
    test -s hc_raw.mmq${mq}.vcf.idx
    """
}
