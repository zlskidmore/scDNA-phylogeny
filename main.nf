include { SELECT_HC4K } from './modules/haplotypecaller/hc4k'

include { START_SCAN2 } from './modules/scan2/master'

include { COUNT_SITES } from './subworkflows/recount'

include { SCAN2_RESCUE; SCAN2_SITES; SCAN2_NORMALIZE } from './modules/scan2/rescue'

include { READ_SAMPLESHEET } from './subworkflows/read_samplesheet'
include { SC_HAPLOTYPECALLER } from './modules/haplotypecaller/call'
include { JOINT_HC } from './subworkflows/haplotypecaller'
include { HC_NORMALIZE } from './modules/haplotypecaller/joint'

include { BUILD_DEPTHS } from './modules/sequoia/matrices'
include { SEQUOIA_TREE } from './modules/sequoia/tree'
include { CONSENSUS_OR } from './modules/consensus/or'
include { HISTORICAL_MERGE } from './modules/consensus/historical'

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

def configuredConbase() {
    def root = requiredFile('conbase_dir')
    ['bin', 'data'].collect { name ->
        file("${root}/${name}", checkIfExists: true, glob: false)
    }
}

workflow CONBASE_ANALYZE {
    donor = donorId()
    if (!params.conbase_json || !params.conbase_dir) {
        error 'Provide --conbase_json and the matching configured --conbase_dir'
    }
    stats = file(params.conbase_json, checkIfExists: true, glob: false)
    source = configuredConbase()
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
    sample = tuple(donor, cram, file("${cram}.crai", checkIfExists: true))
    reference = referenceFiles()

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

def requiredFile(key) {
    if (!params[key]) error "Provide --${key}"
    return file(params[key], checkIfExists: true, glob: false)
}

def callerCounts(label) {
    return tuple(requiredFile(label + '_sites'), requiredFile(label + '_counts'))
}

workflow CONSENSUS {
    CONSENSUS_OR(donorId(), requiredFile('conbase_calls'), requiredFile('hc_calls'), requiredFile('scan2_calls'))
}

workflow DEPTH_INPUTS {
    take:
    donor

    main:
    cb = callerCounts('conbase')
    hc = callerCounts('hc4k')
    sc = callerCounts('scan2')
    BUILD_DEPTHS(donor, cb, hc, sc, tuple(requiredFile('bulk_nr'), requiredFile('bulk_nv')))
    if (params.bulk_presence) {
        HISTORICAL_MERGE(donor, cb, hc, sc, requiredFile('bulk_presence'))
    }

    emit:
    matrices = BUILD_DEPTHS.out.matrices
}

workflow MATRICES {
    DEPTH_INPUTS(donorId())
}

workflow SEQUOIA {
    donor = donorId()
    if (params.nr || params.nv) {
        matrices = tuple(requiredFile('nr'), requiredFile('nv'))
    } else {
        DEPTH_INPUTS(donor)
        matrices = DEPTH_INPUTS.out.matrices
    }
    SEQUOIA_TREE(donor, matrices, requiredFile('phylogeny_script'), requiredFile('mpboot'), requiredFile('r_libs').toString())
}

def referenceFiles() {
    def fasta = requiredFile('fasta')
    tuple(fasta, file("${fasta}.fai", checkIfExists: true, glob: false),
          file("${fasta.parent}/${fasta.baseName}.dict", checkIfExists: true, glob: false))
}

workflow HAPLOTYPECALLER {
    donor = donorId()
    ref = referenceFiles()
    READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
    SC_HAPLOTYPECALLER(READ_SAMPLESHEET.out.cells, ref)
    if (params.normal_vcf) {
        JOINT_HC(donor, SC_HAPLOTYPECALLER.out.gvcf, ref, requiredFile('normal_vcf'))
    }
}

workflow HC_JOINT {
    donor = donorId()
    dir = requiredFile('gvcf_dir')
    ids = requiredFile('cell_names').readLines().collect { it.trim() }
    if (ids.size() != ids.toSet().size() || !ids.every { it ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/ && it != 'BULK' }) {
        error 'Provide a list of unique single-cell IDs'
    }
    calls = Channel.fromList(ids).map { id ->
        def g = file("${dir}/${id}.hc.g.vcf.gz", checkIfExists: true, glob: false)
        tuple([donor_id: donor, cell_id: id], g, file("${g}.tbi", checkIfExists: true, glob: false))
    }
    JOINT_HC(donor, calls, referenceFiles(), requiredFile('normal_vcf'))
}

workflow HC_P21 {
    HC_NORMALIZE(donorId(), requiredFile('subtracted_vcf'))
}

workflow SCAN2 {
    donor = donorId()
    if (params.rescued_muts) {
        rescued = requiredFile('rescued_muts')
    } else {
        root = requiredFile('scan2_objects')
        ids = requiredFile('cell_names').readLines().collect { it.trim() }.sort()
        if (!ids || ids.toSet().size() != ids.size() || !ids.every { it ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/ }) {
            error 'Expected unique SCAN2 sample identifiers'
        }
        objects = ids.collect { file("${root}/${it}/scan2_object.rda", checkIfExists: true, glob: false) }
        SCAN2_RESCUE(donor, objects, ids)
        rescued = SCAN2_RESCUE.out.rescued
    }
    SCAN2_SITES(rescued)
    if (params.scan2_counts) {
        SCAN2_NORMALIZE(donor, SCAN2_SITES.out.sites, requiredFile('scan2_counts'))
    } else if (params.samplesheet) {
        READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
        requests = SCAN2_SITES.out.sites.map { sites -> tuple('scan2', sites) }
        COUNT_SITES(requests, READ_SAMPLESHEET.out.cells, recountReference())
        SCAN2_NORMALIZE(donor, SCAN2_SITES.out.sites, COUNT_SITES.out.counts.map { label, dir -> dir })
    }
}

// Replay the three callers from independent saved checkpoints.
workflow REPLAY_CALLERS {
    donor = donorId()
    source = configuredConbase()
    ANALYZE_CALLS(tuple(donor, requiredFile('conbase_json')), tuple(donor, source))
    HC_NORMALIZE(donor, requiredFile('subtracted_vcf'))
    SCAN2_SITES(requiredFile('rescued_muts'))
    SCAN2_NORMALIZE(donor, SCAN2_SITES.out.sites, requiredFile('scan2_counts'))
    CONSENSUS_OR(donor, ANALYZE_CALLS.out.normalized.map { id, tsv -> tsv }, HC_NORMALIZE.out.calls, SCAN2_NORMALIZE.out.calls)
}

def recountReference() {
    def fasta = requiredFile('fasta')
    tuple(fasta, file("${fasta}.fai", checkIfExists: true, glob: false))
}

workflow RECOUNT {
    donor = donorId()
    READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
    lists = ['hc4k', 'conbase', 'scan2'].findAll { params[it + '_sites'] }
    if (!lists) error 'Supply at least one caller-specific --hc4k_sites, --conbase_sites or --scan2_sites'
    requests = Channel.fromList(lists).map { label -> tuple(label, requiredFile(label + '_sites')) }
    COUNT_SITES(requests, READ_SAMPLESHEET.out.cells, recountReference())
}

workflow SCAN2_MASTER {
    donor = donorId()
    if (!(params.scan2_joblimit?.toString() ==~ /[1-9][0-9]*/)) {
        error 'Specify --scan2_joblimit for the nested SCAN2 scheduler'
    }
    mounts = System.getenv('LSF_DOCKER_VOLUMES')?.trim()
    if (!mounts || !(mounts ==~ /[A-Za-z0-9_ .:\/-]+/) || System.getenv('LSF_DOCKER_NETWORK') != 'host' || System.getenv('LSF_DOCKER_IPC') != 'host') {
        error 'SCAN2 master requires WashU shared mounts and host network and IPC settings'
    }
    resources = requiredFile('scan2_resources')
    ref = referenceFiles()
    READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
    cells = READ_SAMPLESHEET.out.cells.toList().map { rows ->
        if (rows.any { it[1].name != it[0].cell_id + '.bam' }) {
            error 'For the raw SCAN2 worker, use BAM basenames matching cell_id'
        }
        tuple(rows.collect { it[0].cell_id }, rows.collect { it[1] }, rows.collect { it[2] })
    }
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    START_SCAN2(donor, cells, PREPARE_NORMAL_BAM.out.bam, ref, resources, params.scan2_joblimit, mounts)
}

workflow HC4K {
    SELECT_HC4K(donorId(), requiredFile('hc_annotated'))
}

// The OR consensus and the count-based phylogeny are parallel products.
workflow CHECKPOINTS {
    REPLAY_CALLERS()
    SEQUOIA()
}

workflow {
    NORMALIZE_CONBASE()
}
