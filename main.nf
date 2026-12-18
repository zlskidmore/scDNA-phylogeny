include { PREPARE_CALLER; COLLECT_EVIDENCE; ANALYZE_CALLS } from './subworkflows/conbase'
include { CONBASE_NORMALIZE } from './modules/conbase/normalize'
include { GERMLINE_HAPLOTYPECALLER } from './modules/germline/haplotypecaller'
include { GERMLINE_CONCAT_VCF } from './modules/germline/concat_vcf'
include { GERMLINE_FILTERING } from './subworkflows/germline_filtering'
include { PREPARE_NORMAL_BAM } from './subworkflows/prepare_normal_bam'

def primaryChromosomes() {
    (1..22).collect { 'chr' + it } + ['chrX', 'chrY']
}

def donorId() {
    if (!params.donor_id || !(params.donor_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error 'Provide --donor_id starting with a letter or digit, using letters, digits, dots, underscores or hyphens.'
    }
    return params.donor_id.toString()
}

def dbsnpReference() {
    if (!params.dbsnp) {
        error 'Provide --dbsnp pointing to the compressed common dbSNP VCF with an adjacent .tbi'
    }
    def vcf = file(params.dbsnp, checkIfExists: true, glob: false)
    return tuple(vcf, file("${vcf}.tbi", checkIfExists: true, glob: false))
}

workflow NORMALIZE_CONBASE {
    donor = donorId()
    if (!params.mutations) {
        error 'Provide --mutations pointing to single_cell_mutations.tsv'
    }

    mutations = file(params.mutations, checkIfExists: true, glob: false)
    CONBASE_NORMALIZE(tuple(donor, mutations))
}

workflow PREPARE_CONBASE {
    PREPARE_CALLER(donorId())
}

workflow CONBASE_STATS {
    COLLECT_EVIDENCE(donorId())
}

workflow CONBASE_ANALYZE {
    donor = donorId()
    if (!params.conbase_json || !params.conbase_dir) {
        error 'Provide --conbase_json and the matching configured --conbase_dir'
    }
    stats = file(params.conbase_json, checkIfExists: true, glob: false)
    source = ['bin', 'data'].collect { name ->
        file("${params.conbase_dir}/${name}", checkIfExists: true, glob: false)
    }
    ANALYZE_CALLS(tuple(donor, stats), tuple(donor, source))
}

workflow CONBASE {
    COLLECT_EVIDENCE(donorId())
    ANALYZE_CALLS(COLLECT_EVIDENCE.out.stats, COLLECT_EVIDENCE.out.configured)
}

workflow NORMAL_BAM {
    PREPARE_NORMAL_BAM(donorId(), params.normal_bam, params.cram, params.fasta)
    PREPARE_NORMAL_BAM.out.bam.view { sample, bam, bai -> "Normal alignment for ${sample}: ${bam} and ${bai}" }
}

workflow GERMLINE {
    donor = donorId()
    if (!params.cram || !params.fasta) {
        error 'Provide --cram and --fasta with their adjacent indexes'
    }

    primary = primaryChromosomes()
    chromosomes = params.chromosomes == null ? primary : params.chromosomes.toString().split(',', -1).collect { it.trim() }
    if (!primary.containsAll(chromosomes) || chromosomes.toSet().size() != chromosomes.size()) {
        error 'Choose distinct chromosomes from chr1 to chr22, chrX and chrY'
    }

    cram = file(params.cram, checkIfExists: true, glob: false)
    fasta = file(params.fasta, checkIfExists: true, glob: false)
    sample = tuple(donor, cram, file("${cram}.crai", checkIfExists: true))
    reference = tuple(fasta, file("${fasta}.fai", checkIfExists: true),
                      file("${fasta.parent}/${fasta.baseName}.dict", checkIfExists: true))

    fullRun = chromosomes.size() == primary.size()
    dbsnp = fullRun ? dbsnpReference() : null
    calls = GERMLINE_HAPLOTYPECALLER(sample, reference, Channel.fromList(chromosomes))
    if (fullRun) {
        GATHER_GERMLINE(calls)
        GERMLINE_FILTERING(GATHER_GERMLINE.out.normal, dbsnp)
    }
}

// Reuse either the published Nextflow files or the original numbered VCFs.
workflow GERMLINE_CONCAT {
    donor = donorId()
    if (!params.vcf_dir || params.chromosomes != null) {
        error 'Provide --vcf_dir with all 24 chromosome VCFs and omit --chromosomes'
    }
    dir = file(params.vcf_dir, checkIfExists: true, glob: false)
    legacy = !dir.resolve("${donor}.chr1.hc.vcf.gz").exists()
    calls = Channel.fromList(primaryChromosomes()).map { chr ->
        stem = legacy ? chr.substring(3) : "${donor}.${chr}"
        vcf = file("${dir}/${stem}.hc.vcf.gz", checkIfExists: true, glob: false)
        tuple(donor, chr, vcf, file("${vcf}.tbi", checkIfExists: true, glob: false))
    }
    GATHER_GERMLINE(calls)
}

workflow GERMLINE_FILTER {
    donor = donorId()
    if (!params.normal_vcf) {
        error 'Provide --normal_vcf pointing to the unfiltered normal VCF with an adjacent .tbi'
    }
    vcf = file(params.normal_vcf, checkIfExists: true, glob: false)
    tbi = file("${vcf}.tbi", checkIfExists: true, glob: false)
    GERMLINE_FILTERING(tuple(donor, vcf, tbi), dbsnpReference())
}

workflow GATHER_GERMLINE {
    take:
    calls

    main:
    primary = primaryChromosomes()
    ordered = calls.groupTuple().map { donor, chromosomes, vcfs, indexes ->
        if (chromosomes.size() != primary.size() || !chromosomes.containsAll(primary)) {
            error "Expected one VCF per primary chromosome for ${donor}"
        }
        // Apply the same permutation to both lists, regardless of task finish order.
        positions = primary.collect { chromosomes.indexOf(it) }
        tuple(donor, positions.collect { vcfs[it] }, positions.collect { indexes[it] })
    }
    GERMLINE_CONCAT_VCF(ordered)

    emit:
    normal = GERMLINE_CONCAT_VCF.out.normal
}

workflow {
    NORMALIZE_CONBASE()
}
