include { REPLAY_IDENTITIES } from './modules/consensus/replay_identities'
include { CHECK_NORMAL_SAMPLE } from './modules/alignment/check_normal_sample'
include { CONBASE_NORMALIZE } from './modules/conbase/normalize'
include { CONSENSUS_OR } from './modules/consensus/or'
include { GERMLINE_HAPLOTYPECALLER } from './modules/germline/haplotypecaller'
include { HC_CANDIDATE_SITES } from './modules/haplotypecaller/candidate_sites'
include { SELECT_HC4K } from './modules/haplotypecaller/hc4k'
include { HC_NORMALIZE } from './modules/haplotypecaller/joint'
include { HC_MASTER_TABLE as BUILD_HC_MASTER_TABLE } from './modules/haplotypecaller/master_table'
include { HC_MT9 as SELECT_MT9 } from './modules/haplotypecaller/mt9'
include { SCAN2_RESCUE; SCAN2_SITES; SCAN2_NORMALIZE } from './modules/scan2/rescue'
include { BULK_EXCLUSION as EXTRACT_BULK_SITES } from './modules/sequoia/bulk_exclusion'
include { SEQUOIA_TREE } from './modules/sequoia/tree'
include { BOTH_CONBASE } from './subworkflows/both_conbase'
include { savedGvcf; CELL_GVCFS } from './subworkflows/cell_gvcfs'
include { PREPARE_CALLER; COLLECT_EVIDENCE; ANALYZE_CALLS; REPLAY_CONBASE } from './subworkflows/conbase'
include { DEPTH_INPUTS } from './subworkflows/depth_inputs'
include { GATHER_GERMLINE } from './subworkflows/gather_germline'
include { GERMLINE_FILTERING } from './subworkflows/germline_filtering'
include { JOINT_HC } from './subworkflows/haplotypecaller'
include { COUNT_HC_BULK } from './subworkflows/hc_bulk_counts'
include { ANNOTATE_HC_NORMAL } from './subworkflows/hc_normal_annotation'
include { HC_SELECTION } from './subworkflows/hc_selection'
include { phylogenyMode; helperFiles; primaryChromosomes; donorId; dbsnpReference; requiredFile; callerCounts; referenceFiles; mt9Limits; recountReference } from './subworkflows/inputs'
include { PREPARE_NORMAL_BAM } from './subworkflows/prepare_normal_bam'
include { READ_SAMPLESHEET } from './subworkflows/read_samplesheet'
include { VARIANT_ASSIGNMENT; RECOUNT_BULK_SITES } from './subworkflows/variant_assignment'
include { RECONSTRUCT } from './subworkflows/reconstruct'
include { COUNT_SITES } from './subworkflows/recount'
include { scanExecution; SCAN2_INPUTS; RUN_SCAN2; SCAN2_CALLS; savedObjects } from './subworkflows/scan2'
include { SCAN2_GATK_CALLS } from './subworkflows/scan2_gatk'

workflow NORMALIZE_CONBASE {
    donor = donorId()
    if (!params.mutations) {
        error 'Provide --mutations pointing to single_cell_mutations.tsv'
    }

    mutations = file(params.mutations, checkIfExists: true, glob: false)
    CONBASE_NORMALIZE(tuple(donor, mutations), helperFiles(['conbase_tsv_to_consensus_tsv.py']))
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
    chromosomes = params.chromosomes == null ? primary : params.chromosomes.toString().split(',', -1).collect { line -> line.trim() }
    if (!primary.containsAll(chromosomes) || chromosomes.toSet().size() != chromosomes.size()) {
        error 'Choose distinct chromosomes from chr1 to chr22, chrX and chrY'
    }

    cram = file(params.cram, checkIfExists: true, glob: false)
    sample = tuple(donor, cram, file("${cram}.crai", checkIfExists: true))
    reference = referenceFiles()

    fullRun = chromosomes.size() == primary.size()
    dbsnp = fullRun ? dbsnpReference() : null
    CHECK_NORMAL_SAMPLE(cram, params.normal_sample ?: "${donor}_normal")
    checked = CHECK_NORMAL_SAMPLE.out.map { sample }
    calls = GERMLINE_HAPLOTYPECALLER(checked, reference, channel.fromList(chromosomes))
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
    calls = channel.fromList(primaryChromosomes()).map { chr ->
        def stem = legacy ? chr.substring(3) : "${donor}.${chr}"
        def vcf = file("${dir}/${stem}.hc.vcf.gz", checkIfExists: true, glob: false)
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

workflow CONSENSUS {
    CONSENSUS_OR(donorId(), requiredFile('conbase_calls'), requiredFile('hc_calls'), requiredFile('scan2_calls'),
        params.samplesheet ? requiredFile('samplesheet') : [], helperFiles(['consensus_or.py']))
}

workflow MATRICES {
    DEPTH_INPUTS(donorId())
}

workflow SEQUOIA {
    donor = donorId()
    if (params.nr || params.nv) {
        phylogenyMode()
        matrices = tuple(requiredFile('nr'), requiredFile('nv'))
    } else {
        DEPTH_INPUTS(donor)
        matrices = DEPTH_INPUTS.out.matrices
    }
    SEQUOIA_TREE(donor, matrices, helperFiles(['check_depths.py'])[0])
}

workflow HAPLOTYPECALLER {
    donor = donorId()
    ref = referenceFiles()
    READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
    CELL_GVCFS(READ_SAMPLESHEET.out.cells, ref)
    if (params.normal_vcf) {
        JOINT_HC(donor, CELL_GVCFS.out.calls, ref, requiredFile('normal_vcf'))
    }
}

workflow HC_JOINT {
    donor = donorId()
    dir = requiredFile('gvcf_dir')
    if (params.samplesheet) {
        READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
        calls = READ_SAMPLESHEET.out.cells.map { meta, _bam, _bai -> savedGvcf(dir, meta) }
    } else {
        ids = requiredFile('cell_names').readLines().collect { line -> line.trim() }
        if (ids.size() != ids.toSet().size() || !ids.every { cellId -> cellId ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/ && cellId != 'BULK' }) {
            error 'Provide a list of unique single-cell IDs'
        }
        calls = channel.fromList(ids).map { id -> savedGvcf(dir, [donor_id: donor, cell_id: id]) }
    }
    JOINT_HC(donor, calls, referenceFiles(), requiredFile('normal_vcf'))
}

workflow HC_CANDIDATES {
    HC_CANDIDATE_SITES(donorId(), requiredFile('subtracted_vcf'),
        helperFiles(['hc_candidate_sites.py', 'hc_cohort_p21_filter_to_tsv.py', 'filter_hc_historical_primary_chroms.py']))
}

workflow BULK_EXCLUSION {
    EXTRACT_BULK_SITES(donorId(), requiredFile('bulk_vcf'))
}

workflow HC_BULK_COUNTS {
    donor = donorId()
    sites = channel.of(requiredFile('hc_sites'))
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    COUNT_HC_BULK(donor, sites, PREPARE_NORMAL_BAM.out.bam, recountReference())
}

workflow HC_MASTER_TABLE {
    BUILD_HC_MASTER_TABLE(donorId(), requiredFile('hc_candidates'),
                          tuple(requiredFile('tumor_counts'), requiredFile('normal_counts')),
        helperFiles(['hc_master_table.py']))
}

workflow HC_MT9 {
    SELECT_MT9(donorId(), requiredFile('hc_master_table'), requiredFile('hc_mt9_blacklist'), mt9Limits(),
        helperFiles(['hc_mt9.py', 'hc_master_table.py']))
}

workflow HC_P21 {
    HC_NORMALIZE(donorId(), requiredFile('subtracted_vcf'), [],
        helperFiles(['hc_cohort_p21_filter_to_tsv.py', 'filter_hc_historical_primary_chroms.py']))
}

workflow SCAN2 {
    donor = donorId()
    if (params.rescued_muts) {
        rescued = requiredFile('rescued_muts')
    } else {
        root = requiredFile('scan2_objects')
        ids = requiredFile('cell_names').readLines().collect { line -> line.trim() }.sort()
        if (!ids || ids.toSet().size() != ids.size() || !ids.every { cellId -> cellId ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/ }) {
            error 'Expected unique SCAN2 sample identifiers'
        }
        objects = savedObjects(root, ids)
        SCAN2_RESCUE(donor, objects, ids)
        rescued = SCAN2_RESCUE.out.rescued
    }
    SCAN2_SITES(rescued, helperFiles(['sam_extract_scan2_wrescue_sites.py']))
    if (params.scan2_counts) {
        SCAN2_NORMALIZE(donor, SCAN2_SITES.out.sites, requiredFile('scan2_counts'),
            helperFiles(['sam_counts_to_var_presence.py', 'sam_var_presence_to_consensus_tsv.py']))
    } else if (params.samplesheet) {
        READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
        requests = SCAN2_SITES.out.sites.map { sites -> tuple('scan2', sites) }
        COUNT_SITES(requests, READ_SAMPLESHEET.out.cells, recountReference())
        SCAN2_NORMALIZE(donor, SCAN2_SITES.out.sites, COUNT_SITES.out.counts.map { _label, dir -> dir },
            helperFiles(['sam_counts_to_var_presence.py', 'sam_var_presence_to_consensus_tsv.py']))
    }
}

// Replay the three callers from independent saved checkpoints.
workflow REPLAY_CALLERS {
    donor = donorId()
    stats = requiredFile('conbase_json')
    vcf = requiredFile('subtracted_vcf')
    counts = requiredFile('scan2_counts')
    REPLAY_IDENTITIES(donor, vcf, stats, counts, params.samplesheet ? requiredFile('samplesheet') : [],
        helperFiles(['replay_identities.py', 'hc_cohort_p21_filter_to_tsv.py']))
    REPLAY_CONBASE(tuple(donor, stats))
    HC_NORMALIZE(donor, vcf, REPLAY_IDENTITIES.out.map { namesFile -> namesFile.readLines() },
        helperFiles(['hc_cohort_p21_filter_to_tsv.py', 'filter_hc_historical_primary_chroms.py']))
    SCAN2_SITES(requiredFile('rescued_muts'), helperFiles(['sam_extract_scan2_wrescue_sites.py']))
    SCAN2_NORMALIZE(donor, SCAN2_SITES.out.sites, requiredFile('scan2_counts'),
        helperFiles(['sam_counts_to_var_presence.py', 'sam_var_presence_to_consensus_tsv.py']))
    CONSENSUS_OR(donor, REPLAY_CONBASE.out.normalized.map { _id, tsv -> tsv }, HC_NORMALIZE.out.calls, SCAN2_NORMALIZE.out.calls,
        params.samplesheet ? requiredFile('samplesheet') : [], helperFiles(['consensus_or.py']))
}

workflow ASSIGN_FROM_COUNTS {
    donor = donorId()
    tree = requiredFile('tree')
    cb = callerCounts('conbase')
    hc = callerCounts('hc4k')
    sc = callerCounts('scan2')
    READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
    if (params.bulk_sites) {
        sites = channel.value(requiredFile('bulk_sites'))
    } else {
        EXTRACT_BULK_SITES(donor, requiredFile('bulk_vcf'))
        sites = EXTRACT_BULK_SITES.out.sites
    }
    RECOUNT_BULK_SITES(sites, READ_SAMPLESHEET.out.cells, recountReference())
    VARIANT_ASSIGNMENT(donor, tree, cb, hc, sc, RECOUNT_BULK_SITES.out.evidence)
}

workflow RECOUNT {
    donor = donorId()
    READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
    lists = ['hc4k', 'conbase', 'scan2'].findAll { caller -> params[caller + '_sites'] }
    if (!lists) error 'Supply at least one caller-specific --hc4k_sites, --conbase_sites or --scan2_sites'
    requests = channel.fromList(lists).map { label -> tuple(label, requiredFile(label + '_sites')) }
    COUNT_SITES(requests, READ_SAMPLESHEET.out.cells, recountReference())
}

// Validation entry point. Never feed a partial genome to SCAN2.
workflow SCAN2_GATK {
    donor = donorId()
    SCAN2_INPUTS(donor)
    SCAN2_GATK_CALLS(SCAN2_INPUTS.out.cohort, SCAN2_INPUTS.out.normal,
                     referenceFiles(), requiredFile('scan2_resources'))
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
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    ANNOTATE_HC_NORMAL(donor, channel.value(requiredFile('hc_mt9')), PREPARE_NORMAL_BAM.out.bam, recountReference())
}

workflow HC4K {
    SELECT_HC4K(donorId(), requiredFile('hc_annotated'), helperFiles(['hc4k.py']))
}

// The OR consensus and the count-based phylogeny are parallel products.
workflow CHECKPOINTS {
    REPLAY_CALLERS()
    SEQUOIA()
}

// One donor per run. The SCAN2 scheduler is only started for an explicit raw request.
workflow FULL {
    if (params.hc_annotated || params.hc4k_sites) {
        error 'FULL generates HC4K sites. Remove --hc_annotated and --hc4k_sites or use a standalone entry point.'
    }
    donor = donorId()
    if (params.chromosomes) error 'FULL always calls the complete primary chromosome set'
    ref = referenceFiles()
    db = dbsnpReference()
    if (phylogenyMode() == 'singlecell' && params.variant_assignment.toString() == 'false') {
        bulk = channel.empty()
    } else if (params.bulk_sites) {
        bulk = channel.value(requiredFile('bulk_sites'))
    } else {
        EXTRACT_BULK_SITES(donor, requiredFile('bulk_vcf'))
        bulk = EXTRACT_BULK_SITES.out.sites
    }
    PREPARE_CALLER(donor)
    // Gate both caller branches on the header check, without restaging any alignments.
    CHECK_NORMAL_SAMPLE(requiredFile(params.normal_bam ? 'normal_bam' : 'cram'),
                        params.normal_sample ?: "${donor}_normal")
    cells = PREPARE_CALLER.out.individual.combine(CHECK_NORMAL_SAMPLE.out)
        .map { meta, bam, bai, _checked -> tuple(meta, bam, bai) }
    cohort = PREPARE_CALLER.out.cells
    normal = PREPARE_CALLER.out.normal.combine(CHECK_NORMAL_SAMPLE.out)
        .map { sample, bam, bai, _checked -> tuple(sample, bam, bai) }.first()
    aligned = normal.map { _sample, bam, bai -> tuple(donor, bam, bai) }
    GERMLINE_HAPLOTYPECALLER(aligned, ref, channel.fromList(primaryChromosomes()))
    GATHER_GERMLINE(GERMLINE_HAPLOTYPECALLER.out)
    GERMLINE_FILTERING(GATHER_GERMLINE.out.normal, db)
    normalVcf = GATHER_GERMLINE.out.normal.map { _id, vcf, _index -> vcf }

    HC_SELECTION(donor, cells, normal, ref, normalVcf)
    SCAN2_CALLS(donor, cohort, normal, ref)
    BOTH_CONBASE(PREPARE_CALLER.out.prepared, cohort, normal, GERMLINE_FILTERING.out.sites,
                 GERMLINE_FILTERING.out.hets, tuple(ref[0], ref[1]))
    RECONSTRUCT(donor, cells, ref, bulk, HC_SELECTION.out.sites, BOTH_CONBASE.out.het_sites,
                SCAN2_CALLS.out.sites, BOTH_CONBASE.out.calls, HC_SELECTION.out.calls)
}

// Strict DSL2 has one entry workflow. Select a named analysis with --entry.
workflow {
    if (params.entry == 'FULL') FULL()

    // Normal and germline
    else if (params.entry == 'NORMAL_BAM') NORMAL_BAM()
    else if (params.entry == 'GERMLINE') GERMLINE()
    else if (params.entry == 'GERMLINE_CONCAT') GERMLINE_CONCAT()
    else if (params.entry == 'GERMLINE_FILTER') GERMLINE_FILTER()

    // Conbase
    else if (params.entry == 'NORMALIZE_CONBASE') NORMALIZE_CONBASE()
    else if (params.entry == 'PREPARE_CONBASE') PREPARE_CONBASE()
    else if (params.entry == 'CONBASE_STATS') CONBASE_STATS()
    else if (params.entry == 'CONBASE_ANALYZE') CONBASE_ANALYZE()
    else if (params.entry == 'CONBASE') CONBASE()

    // Single-cell HaplotypeCaller and bulk evidence
    else if (params.entry == 'HAPLOTYPECALLER') HAPLOTYPECALLER()
    else if (params.entry == 'HC_JOINT') HC_JOINT()
    else if (params.entry == 'HC_CANDIDATES') HC_CANDIDATES()
    else if (params.entry == 'HC_BULK_COUNTS') HC_BULK_COUNTS()
    else if (params.entry == 'HC_MASTER_TABLE') HC_MASTER_TABLE()
    else if (params.entry == 'HC_MT9') HC_MT9()
    else if (params.entry == 'HC_NORMAL_ANNOTATION') HC_NORMAL_ANNOTATION()
    else if (params.entry == 'HC_P21') HC_P21()
    else if (params.entry == 'HC4K') HC4K()
    else if (params.entry == 'BULK_EXCLUSION') BULK_EXCLUSION()

    // SCAN2
    else if (params.entry == 'SCAN2') SCAN2()
    else if (params.entry == 'SCAN2_MASTER') SCAN2_MASTER()
    else if (params.entry == 'SCAN2_GATK') SCAN2_GATK()

    // Replay, consensus and phylogeny
    else if (params.entry == 'REPLAY_CALLERS') REPLAY_CALLERS()
    else if (params.entry == 'RECOUNT') RECOUNT()
    else if (params.entry == 'CONSENSUS') CONSENSUS()
    else if (params.entry == 'MATRICES') MATRICES()
    else if (params.entry == 'SEQUOIA') SEQUOIA()
    else if (params.entry == 'VARIANT_ASSIGNMENT') ASSIGN_FROM_COUNTS()
    else if (params.entry == 'CHECKPOINTS') CHECKPOINTS()

    else error "Unknown --entry: ${params.entry}"
}
