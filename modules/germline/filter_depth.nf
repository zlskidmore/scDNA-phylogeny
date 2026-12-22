process GERMLINE_FILTER_DEPTH {
    tag "${donor_id}"
    publishDir "${params.outdir}/germline", mode: 'copy', overwrite: true, saveAs: { n ->
        task.ext.curated && (!n.endsWith('.dp6.vcf.gz') && !n.endsWith('.dp6.vcf.gz.tbi')) ? null : n
    }

    input:
    tuple val(donor_id), path(vcf), path(tbi)

    output:
    tuple val(donor_id), path("${passed}"), path("${passed}.tbi"), emit: passed
    tuple val(donor_id), path("${depth}"), path("${depth}.tbi"), emit: depth

    script:
    expected = params.normal_sample ?: "${donor_id}_normal"
    if (!(expected ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) error 'Invalid normal sample ID'
    passed = "${donor_id}_normal.snps.pass.vcf.gz"
    depth = "${donor_id}_normal.snps.pass.dp6.vcf.gz"
    """
    bcftools view -f PASS -Oz -o "${passed}" "${vcf}"
    bcftools index -t "${passed}"

    bcftools view -e 'INFO/DP < 6' -Oz -o "${depth}" "${passed}"
    bcftools index -t "${depth}"

    samples=\$(bcftools query -l "${depth}")
    if [[ "\$samples" != "${expected}" ]]; then
        echo "Expected exactly one sample named ${expected}. Observed [\$samples]" >&2
        exit 1
    fi
    """
}
