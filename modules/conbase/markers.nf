process ALL_HET_MARKERS {
    tag "$donor"
    input:
    tuple val(donor), path(vcf), path(tbi)
    output:
    tuple val(donor), path('all_hets.tsv')
    script:
    """
    printf 'CHROM\\tPOS\\tREF\\tALT\\n' > all_hets.tsv
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' "${vcf}" >> all_hets.tsv
    """
}

process CONBASE_HET_SITES {
    tag "$donor"
    publishDir "${params.outdir}/conbase/het", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }
    input:
    tuple val(donor), path(tsv)
    output:
    path "${donor}.conbase_het.tsv"
    script:
    """
    cut -f1-4 "${tsv}" > "${donor}.conbase_het.tsv"
    """
}
