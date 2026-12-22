process SC_GATHER_GVCFS {
    tag "${meta.donor_id}:${meta.cell_id}"
    publishDir "${params.outdir}/haplotypecaller/gvcf", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(meta), path(parts), path(indexes)
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple val(meta), path("${meta.cell_id}.hc.g.vcf.gz"), path("${meta.cell_id}.hc.g.vcf.gz.tbi"), emit: gvcf

    script:
    def inputs = parts.collect { inputFile -> "-I \"${inputFile}\"" }.join(' ')
    def result = "${meta.cell_id}.hc.g.vcf.gz"
    """
    java -Xmx4g -jar /gatk/gatk-package-4.6.1.0-local.jar GatherVcfs \\
        ${inputs} -O "${result}" --CREATE_INDEX false
    java -Xmx4g -jar /gatk/gatk-package-4.6.1.0-local.jar IndexFeatureFile -I "${result}"
    test -s "${result}.tbi"
    bash "helpers/check_gvcf.sh" "${result}" "${meta.sample_id}"
    """
}
