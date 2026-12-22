process HC_COMBINE {
    tag "$donor"
    input:
    tuple val(donor), path(gvcfs), path(indexes), val(samples)
    tuple path(fasta), path(fai), path(dict)
    path(helpers, stageAs: 'helpers/*')

    output:
    tuple path('cohort.g.vcf.gz'), path('cohort.g.vcf.gz.tbi')
    script:
    inputs = gvcfs.collect { inputFile -> "-V '${inputFile}'" }.join(' ')
    """
    if (( ${samples.size()} < 2 )); then
        echo 'Joint calling needs at least two distinct cells' >&2
        exit 1
    fi
    samples=(${samples.join(' ')})
    i=0
    for g in ${gvcfs.join(' ')}; do
        test -s "\$g.tbi"
        bash "helpers/check_gvcf.sh" "\$g" "\${samples[i]}"
        i=\$((i+1))
    done
    java -Xmx28g -jar /gatk/gatk-package-4.6.1.0-local.jar CombineGVCFs -R "${fasta}" ${inputs} -O cohort.g.vcf.gz
    """
}

process HC_GENOTYPE {
    input:
    tuple path(vcf), path(tbi)
    tuple path(fasta), path(fai), path(dict)
    output:
    tuple path('joint.vcf.gz'), path('joint.vcf.gz.tbi')
    script:
    """
    java -Xmx28g -jar /gatk/gatk-package-4.6.1.0-local.jar GenotypeGVCFs -R "${fasta}" -V "${vcf}" -O joint.vcf.gz
    """
}

process HC_SNPS {
    input:
    tuple path(vcf), path(tbi)
    output:
    tuple path('snps.vcf.gz'), path('snps.vcf.gz.tbi')
    script:
    """
    java -Xmx28g -jar /gatk/gatk-package-4.6.1.0-local.jar SelectVariants -select-type SNP -V "${vcf}" -O snps.vcf.gz
    """
}

process HC_FILTER {
    input:
    tuple path(vcf), path(tbi)
    output:
    tuple path('filtered.vcf.gz'), path('filtered.vcf.gz.tbi')
    script:
    """
    java -Xmx28g -jar /gatk/gatk-package-4.6.1.0-local.jar VariantFiltration \\
        -filter "QD < 2.0" --filter-name QD2 -filter "QUAL < 30.0" --filter-name QUAL30 \\
        -filter "SOR > 3.0" --filter-name SOR3 -filter "FS > 60.0" --filter-name FS60 \\
        -filter "MQ < 40.0" --filter-name MQ40 -V "${vcf}" -O filtered.vcf.gz
    """
}

process HC_PASS {
    input:
    tuple path(vcf), path(tbi)
    output:
    tuple path('pass.vcf.gz'), path('pass.vcf.gz.tbi')
    script:
    """
    java -Xmx28g -jar /gatk/gatk-package-4.6.1.0-local.jar SelectVariants --exclude-filtered --create-output-variant-index true -V "${vcf}" -O pass.vcf.gz
    """
}

process HC_SUBTRACT {
    input:
    tuple path(vcf), path(tbi)
    path 'normal.vcf.gz'
    output:
    path 'subtracted.vcf'
    script:
    """
    bedtools intersect -v -header -a "${vcf}" -b normal.vcf.gz > subtracted.vcf
    """
}

process HC_COMPRESS {
    publishDir "${params.outdir}/haplotypecaller", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }
    input:
    path vcf
    output:
    path 'subtracted.vcf.gz', emit: vcf
    path 'subtracted.vcf.gz.tbi'
    script:
    """
    bgzip -c "${vcf}" > subtracted.vcf.gz
    tabix -p vcf subtracted.vcf.gz
    """
}

process HC_NORMALIZE {
    publishDir "${params.outdir}/haplotypecaller", mode: 'copy', overwrite: true, saveAs: { n ->
        task.ext.curated && (n.endsWith('.summary.tsv')) ? null : n
    }
    input:
    val donor
    path vcf
    val sampleMap
    path(helpers, stageAs: 'helpers/*')

    output:
    path "${donor}.hc.normalized.tsv", emit: calls
    path '*.summary.tsv'
    script:
    """
    python3 -B "helpers/hc_cohort_p21_filter_to_tsv.py" --vcf "${vcf}" ${sampleMap ? "--sample-map " + sampleMap.join(" ") : ""} ${params.historical_cell_names ? "--historical-donor " + donor : ""} \\
        --called-in-min 2 --gq-min 30 --qd-min 6 --dp-min 6 --var-min 3 \\
        --out ./all.tsv --summary ./p21.summary.tsv
    python3 -B "helpers/filter_hc_historical_primary_chroms.py" --input all.tsv \\
        --output ${donor}.hc.normalized.tsv --summary primary.summary.tsv
    """
}
