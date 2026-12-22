process BULK_EXCLUSION {
    tag "$donor"
    publishDir "${params.outdir}/sequoia", mode: 'copy', overwrite: true

    input:
    val donor
    path vcf

    output:
    path "${donor}.bulk_sites.tsv", emit: sites

    script:
    """
    set -eo pipefail
    export LC_ALL=C
    printf 'CHROM\\tPOS\\tREF\\tALT\\n' > "${donor}.bulk_sites.tsv"
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\n' "${vcf}" |
        awk -F '\\t' 'BEGIN {OFS="\\t"} \$5=="PASS" && \$3~/^[ACGT]\$/ && \$4~/^[ACGT]\$/ && \$3!=\$4 {print \$1,\$2,\$3,\$4}' |
        sort -u >> "${donor}.bulk_sites.tsv"
    if [[ \$(wc -l < "${donor}.bulk_sites.tsv") -lt 2 ]]; then
        echo "No PASS biallelic SNVs found. Check that --bulk_vcf is a filtered somatic VCF." >&2
        exit 1
    fi
    """
}
