process SCAN2_GATK_SCATTER {
    tag "MQ${mq} chunk ${chunk} ${region}"
    container params.scan2_image

    input:
    tuple val(mq), val(chunk), val(region)
    tuple val(samples), path(bams, stageAs: 'inputs/*'), path(indexes, stageAs: 'inputs/*')
    tuple path(fasta), path(fai), path(dict)
    tuple path(dbsnp), path(dbsnp_idx)

    output:
    tuple val(mq), val(chunk), path("${prefix}.vcf"), path("${prefix}.vcf.idx")

    script:
    prefix = "hc_raw.mmq${mq}_chunk${chunk}"
    def inputs = bams.collect { inputFile -> "-I '${inputFile}'" }.join(' ')
    """
    export PATH="/miniconda3/envs/scan2/bin:\$PATH" OPENBLAS_NUM_THREADS=1
    unset JAVA_HOME
    gatk HaplotypeCaller --java-options '-Xmx3500M -Xms3500M' \\
        --dont-use-soft-clipped-bases --dbsnp "${dbsnp}" \\
        --minimum-mapping-quality ${mq} --emit-ref-confidence NONE \\
        -L "${region}" -R "${fasta}" ${inputs} -O "${prefix}.vcf"
    test -s "${prefix}.vcf.idx"
    awk -F '\\t' '/^#CHROM/ { for(i=10;i<=NF;i++) print \$i; exit }' "${prefix}.vcf" | LC_ALL=C sort > observed.txt
    diff <(printf '%s\\n' ${samples.join(' ')} | LC_ALL=C sort) observed.txt
    """
}
