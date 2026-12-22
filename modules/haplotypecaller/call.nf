process SC_HAPLOTYPECALLER {
    tag "${meta.donor_id}:${meta.cell_id}:${region.number}"
    publishDir "${params.outdir}/haplotypecaller/gvcf", mode: 'copy', overwrite: true, pattern: '*.hc.g.vcf.gz*', saveAs: { n -> task.ext.curated ? null : n }
    input:
    tuple val(meta), path(bam), path(bai), val(region)
    tuple path(fasta), path(fai), path(dict)
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple val(meta), val(region.number), path("${outputName}"), path("${outputName}.tbi"), emit: gvcf
    script:
    outputName = region.bed ? "part.${region.number}.g.vcf.gz" : "${meta.cell_id}.hc.g.vcf.gz"
    def intervals = region.bed ? "--native-pair-hmm-threads ${task.cpus} -L region.bed" : ''
    def writeBed = region.bed ? "cat > region.bed <<'BED'\n${region.bed.join('\n')}\nBED" : ''
    """
    ${writeBed}
    java -Xms4g -Xmx\${HC_HEAP:-24g} -jar /gatk/gatk-package-4.6.1.0-local.jar HaplotypeCaller \\
        -R "${fasta}" -I "${bam}" -O "${outputName}" -ERC GVCF --minimum-mapping-quality 20 ${intervals}
    java -Xms1g -Xmx4g -jar /gatk/gatk-package-4.6.1.0-local.jar IndexFeatureFile -I "${outputName}"
    test -s "${outputName}.tbi"
    bash "helpers/check_gvcf.sh" "${outputName}" "${meta.sample_id}"
    """
}
