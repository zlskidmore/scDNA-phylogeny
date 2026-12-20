include { BULK_EXCLUSION as EXTRACT_BULK_SITES } from './modules/sequoia/bulk_exclusion'
include { ANNOTATE_HC_NORMAL } from './subworkflows/hc_normal_annotation'
include { HC_MT9 as SELECT_MT9 } from './modules/haplotypecaller/mt9'
include { HC_MASTER_TABLE as BUILD_HC_MASTER_TABLE } from './modules/haplotypecaller/master_table'
include { COUNT_HC_BULK } from './subworkflows/hc_bulk_counts'
include { HC_CANDIDATE_SITES } from './modules/haplotypecaller/candidate_sites'
include { SCAN2_GATK_CALLS } from './subworkflows/scan2_gatk'
include { BOTH_CONBASE } from './subworkflows/both_conbase'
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

include { PREPARE_CALLER; COLLECT_EVIDENCE; ANALYZE_CALLS; REPLAY_CONBASE } from './subworkflows/conbase'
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
    REPLAY_CONBASE(tuple(donorId(), requiredFile('conbase_json')))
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
    SEQUOIA_TREE(donor, matrices, file("${projectDir}/bin/check_depths.py"))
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

workflow HC_CANDIDATES {
    HC_CANDIDATE_SITES(donorId(), requiredFile('subtracted_vcf'))
}

workflow BULK_EXCLUSION {
    EXTRACT_BULK_SITES(donorId(), requiredFile('bulk_vcf'))
}

workflow HC_BULK_COUNTS {
    donor = donorId()
    sites = Channel.of(requiredFile('hc_sites'))
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    COUNT_HC_BULK(donor, sites, PREPARE_NORMAL_BAM.out.bam, recountReference())
}

workflow HC_MASTER_TABLE {
    BUILD_HC_MASTER_TABLE(donorId(), requiredFile('hc_candidates'),
                          tuple(requiredFile('tumor_counts'), requiredFile('normal_counts')))
}

def mt9Limits() {
    def limits = [:]
    for (field in ['tumor_depth', 'normal_depth', 'tumor_vaf', 'normal_vaf']) {
        def key = 'hc_mt9_max_' + field
        def value = params[key]?.toString()
        if (field.endsWith('depth')) {
            if (!(value ==~ /[1-9][0-9]*/)) error "Provide a positive integer for --${key}"
        } else if (!value?.isBigDecimal() || value.toBigDecimal() < 0 || value.toBigDecimal() > 1) {
            error "Provide a fraction from 0 to 1 for --${key}"
        }
        limits[field] = value
    }
    return limits
}

workflow HC_MT9 {
    SELECT_MT9(donorId(), requiredFile('hc_master_table'), requiredFile('hc_mt9_blacklist'), mt9Limits())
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
    REPLAY_CONBASE(tuple(donor, requiredFile('conbase_json')))
    HC_NORMALIZE(donor, requiredFile('subtracted_vcf'))
    SCAN2_SITES(requiredFile('rescued_muts'))
    SCAN2_NORMALIZE(donor, SCAN2_SITES.out.sites, requiredFile('scan2_counts'))
    CONSENSUS_OR(donor, REPLAY_CONBASE.out.normalized.map { id, tsv -> tsv }, HC_NORMALIZE.out.calls, SCAN2_NORMALIZE.out.calls)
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

def scanExecution() {
    if (!(params.scan2_gatk in ['native', 'nextflow'])) error 'Use --scan2_gatk native or nextflow'
    if (params.scan2_chunk != null) error '--scan2_chunk is restricted to -entry SCAN2_GATK'
    def profiles = workflow.profile.tokenize(',')
    if (profiles.contains('scan2_docker')) {
        if (profiles.contains('washu')) error 'Choose one SCAN2 execution profile'
        if (!(params.scan2_local_cpus?.toString() ==~ /[1-9][0-9]*/)) {
            error 'Specify a positive integer for --scan2_local_cpus'
        }
        return [mode: 'local', limit: params.scan2_local_cpus as int]
    }
    if (!profiles.contains('washu')) error 'Use -profile washu or -profile scan2_docker for raw SCAN2'
    if (!(params.scan2_joblimit?.toString() ==~ /[1-9][0-9]*/)) {
        error 'Specify --scan2_joblimit for the nested SCAN2 scheduler'
    }
    def mounts = System.getenv('LSF_DOCKER_VOLUMES')?.trim()
    if (!mounts || !(mounts ==~ /[A-Za-z0-9_ .:\/-]+/) || System.getenv('LSF_DOCKER_NETWORK') != 'host' || System.getenv('LSF_DOCKER_IPC') != 'host') {
        error 'SCAN2 master requires WashU shared mounts and host network and IPC settings'
    }
    return [mode: 'lsf', limit: params.scan2_joblimit, mounts: mounts]
}

workflow SCAN2_INPUTS {
    take:
    donor

    main:
    READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
    cells = READ_SAMPLESHEET.out.cells.toList().map { rows ->
        if (rows.any { !it[1].name.endsWith('.bam') || it[1].name.contains(' ') }) {
            error 'Use .bam filenames without spaces for the raw SCAN2 worker'
        }
        if (rows.collect { it[1].name }.toSet().size() != rows.size()) error 'SCAN2 needs unique BAM filenames'
        tuple(rows.collect { it[0].sample_id }, rows.collect { it[1] }, rows.collect { it[2] })
    }
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    emit:
    cohort = cells
    normal = PREPARE_NORMAL_BAM.out.bam
}

// Validation entry point. Never feed a partial genome to SCAN2.
workflow SCAN2_GATK {
    donor = donorId()
    SCAN2_INPUTS(donor)
    SCAN2_GATK_CALLS(SCAN2_INPUTS.out.cohort, SCAN2_INPUTS.out.normal,
                     referenceFiles(), requiredFile('scan2_resources'))
}

workflow RUN_SCAN2 {
    take:
    donor
    cells
    normal
    ref
    resources
    execution

    main:
    if (params.scan2_gatk == 'nextflow') {
        SCAN2_GATK_CALLS(cells, normal, ref, resources)
        vcfs = SCAN2_GATK_CALLS.out.files
    } else {
        vcfs = []
    }
    START_SCAN2(donor, cells, normal, ref, resources, execution, file("${projectDir}/bin/scan2_worker.sh"), vcfs)

    emit:
    objects = START_SCAN2.out.objects
}

workflow SCAN2_MASTER {
    donor = donorId()
    execution = scanExecution()
    SCAN2_INPUTS(donor)
    RUN_SCAN2(donor, SCAN2_INPUTS.out.cohort, SCAN2_INPUTS.out.normal,
              referenceFiles(), requiredFile('scan2_resources'), execution)
}

workflow HC_NORMAL_ANNOTATION {
    donor = donorId()
    if (params.normal_bam && params.cram) error 'Choose either --normal_bam or --cram'
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    ANNOTATE_HC_NORMAL(donor, Channel.value(requiredFile('hc_mt9')), PREPARE_NORMAL_BAM.out.bam, recountReference())
}

workflow HC4K {
    SELECT_HC4K(donorId(), requiredFile('hc_annotated'))
}

// The OR consensus and the count-based phylogeny are parallel products.
workflow CHECKPOINTS {
    REPLAY_CALLERS()
    SEQUOIA()
}

// One donor per run. The SCAN2 scheduler is only started for an explicit raw request.
workflow FULL {
    runMt9 = [params.hc_mt9_blacklist, params.hc_mt9_max_tumor_depth, params.hc_mt9_max_normal_depth,
              params.hc_mt9_max_tumor_vaf, params.hc_mt9_max_normal_vaf].any { it != null }
    if (runMt9 && !params.tumor_bam && !params.tumor_cram)
        error 'MT9 in FULL requires --tumor_bam or --tumor_cram'
    donor = donorId()
    if (params.chromosomes) error 'FULL always calls the complete primary chromosome set'
    ref = referenceFiles()
    db = dbsnpReference()
    if (params.bulk_sites) {
        bulk = Channel.value(requiredFile('bulk_sites'))
    } else {
        EXTRACT_BULK_SITES(donor, requiredFile('bulk_vcf'))
        bulk = EXTRACT_BULK_SITES.out.sites
    }
    if (!runMt9 && !params.hc_annotated && !params.hc4k_sites)
        error 'Provide --hc_annotated, --hc4k_sites or configure MT9 generation'
    if (runMt9) {
        mask = requiredFile('hc_mt9_blacklist')
        limits = mt9Limits()
    }
    if (params.scan2_objects) {
        objectRoot = requiredFile('scan2_objects')
    } else {
        resourceDir = requiredFile('scan2_resources')
        execution = scanExecution()
    }

    PREPARE_CALLER(donor)
    cells = PREPARE_CALLER.out.individual
    cohort = PREPARE_CALLER.out.cells
    normal = PREPARE_CALLER.out.normal
    aligned = normal.map { sample, bam, bai -> tuple(donor, bam, bai) }
    if (!params.normal_bam) aligned = aligned.first()
    GERMLINE_HAPLOTYPECALLER(aligned, ref, Channel.fromList(primaryChromosomes()))
    GATHER_GERMLINE(GERMLINE_HAPLOTYPECALLER.out)
    GERMLINE_FILTERING(GATHER_GERMLINE.out.normal, db)
    normalVcf = GATHER_GERMLINE.out.normal.map { id, vcf, index -> vcf }

    SC_HAPLOTYPECALLER(cells, ref)
    JOINT_HC(donor, SC_HAPLOTYPECALLER.out.gvcf, ref, normalVcf)
    if (params.tumor_bam || params.tumor_cram) {
        COUNT_HC_BULK(donor, JOINT_HC.out.candidate_sites, normal, tuple(ref[0], ref[1]))
        bulkCounts = COUNT_HC_BULK.out.counts.map { label, dir ->
            tuple(dir.resolve('tumor.counts'), dir.resolve('normal.counts'))
        }
        BUILD_HC_MASTER_TABLE(donor, JOINT_HC.out.candidates, bulkCounts)
        if (runMt9) {
            SELECT_MT9(donor, BUILD_HC_MASTER_TABLE.out.table, mask, limits)
        }
    }
    // Preserve the existing checkpoint priority when replaying a historical run.
    if (params.hc4k_sites && !params.hc_annotated) {
        hcSites = Channel.value(requiredFile('hc4k_sites'))
    } else {
        if (params.hc_annotated) {
            annotated = requiredFile('hc_annotated')
        } else {
            ANNOTATE_HC_NORMAL(donor, SELECT_MT9.out.table, normal, tuple(ref[0], ref[1]))
            annotated = ANNOTATE_HC_NORMAL.out.annotated
        }
        SELECT_HC4K(donor, annotated)
        hcSites = SELECT_HC4K.out.sites
    }
    BOTH_CONBASE(PREPARE_CALLER.out.prepared, cohort, normal, GERMLINE_FILTERING.out.sites,
                 GERMLINE_FILTERING.out.hets, tuple(ref[0], ref[1]))

    scanCells = cohort.map { id, metadata, bams, indexes ->
        if (bams.collect { it.name }.toSet().size() != bams.size()) error 'SCAN2 needs unique BAM filenames'
        tuple(metadata.collect { it.sample_id }, bams, indexes)
    }
    labels = scanCells.map { ids, bams, indexes -> ids.toSorted() }
    if (params.scan2_objects) {
        objects = labels.map { ids ->
            ids.collect { file("${objectRoot}/${it}/scan2_object.rda", checkIfExists: true, glob: false) }
        }
    } else {
        RUN_SCAN2(donor, scanCells, normal, ref, resourceDir, execution)
        objects = RUN_SCAN2.out.objects.map { paths -> paths.sort { it.parent.name } }
    }
    SCAN2_RESCUE(donor, objects, labels)
    SCAN2_SITES(SCAN2_RESCUE.out.rescued)

    // Only approved site sets enter the phylogeny. OR calls are independent.
    requests = hcSites.map { tuple('hc4k', it) }
        .mix(BOTH_CONBASE.out.het_sites.map { tuple('conbase', it) },
             SCAN2_SITES.out.sites.map { tuple('scan2', it) })
    COUNT_SITES(requests, cells, tuple(ref[0],ref[1]))
    paired = requests.join(COUNT_SITES.out.counts, failOnMismatch: true, failOnDuplicate: true)
    cb = paired.filter { it[0] == 'conbase' }.map { label, sites, counts -> tuple(sites, counts) }
    hc = paired.filter { it[0] == 'hc4k' }.map { label, sites, counts -> tuple(sites, counts) }
    sc = paired.filter { it[0] == 'scan2' }.map { label, sites, counts -> tuple(sites, counts) }
    SCAN2_NORMALIZE(donor, SCAN2_SITES.out.sites, sc.map { sites, counts -> counts })
    CONSENSUS_OR(donor, BOTH_CONBASE.out.calls, JOINT_HC.out.calls_tsv, SCAN2_NORMALIZE.out.calls)
    if (params.bulk_presence) {
        HISTORICAL_MERGE(donor, cb, hc, sc, requiredFile('bulk_presence'))
    }
    BUILD_DEPTHS(donor, cb, hc, sc, bulk.map { sites -> tuple(sites, sites) })
    SEQUOIA_TREE(donor, BUILD_DEPTHS.out.matrices, file("${projectDir}/bin/check_depths.py"))
}

workflow {
    NORMALIZE_CONBASE()
}
