include { helperFiles } from './inputs'
include { CONBASE_FROM_JSON } from '../modules/conbase/from_json'
include { READ_SAMPLESHEET } from './read_samplesheet'
include { PREPARE_NORMAL_BAM } from './prepare_normal_bam'
include { CONBASE_PREPARE } from '../modules/conbase/prepare'
include { CONBASE_STATS } from '../modules/conbase/stats'
include { CONBASE_ANALYZE } from '../modules/conbase/analyze'
include { CONBASE_NORMALIZE } from '../modules/conbase/normalize'

workflow PREPARE_CALLER {
    take:
    donor

    main:
    if (!params.samplesheet) error 'Provide --samplesheet'
    READ_SAMPLESHEET(params.samplesheet, donor)
    cohort = READ_SAMPLESHEET.out.cells.toList().map { rows ->
        if (rows.size() < 2) error 'Conbase requires at least two cells'
        tuple(donor, rows.collect { row -> row[0] }, rows.collect { row -> row[1] }, rows.collect { row -> row[2] })
    }
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    CONBASE_PREPARE(cohort, PREPARE_NORMAL_BAM.out.bam,
                     helperFiles(['Params.py', 'washu.patch'], 'assets/conbase'),
                     helperFiles(['prepare_conbase.py'])[0])

    emit:
    prepared = CONBASE_PREPARE.out.prepared
    cells = cohort
    individual = READ_SAMPLESHEET.out.cells
    normal = PREPARE_NORMAL_BAM.out.bam
}

workflow COLLECT_EVIDENCE {
    take:
    donor

    main:
    if (!params.germline_sites || !params.fasta) {
        error 'Provide --germline_sites and --fasta for Conbase statistics'
    }
    sites = file(params.germline_sites, checkIfExists: true, glob: false)
    fasta = file(params.fasta, checkIfExists: true, glob: false)
    fai = file("${fasta}.fai", checkIfExists: true, glob: false)
    PREPARE_CALLER(donor)
    CONBASE_STATS(PREPARE_CALLER.out.prepared, PREPARE_CALLER.out.cells,
                  PREPARE_CALLER.out.normal, tuple(donor, sites), tuple(fasta, fai))

    emit:
    stats = CONBASE_STATS.out.stats
    configured = PREPARE_CALLER.out.prepared.map { id, dir, _manifest, _names ->
        tuple(id, dir)
    }
}

workflow ANALYZE_CALLS {
    take:
    stats
    configured

    main:
    CONBASE_ANALYZE(stats, configured)
    CONBASE_NORMALIZE(CONBASE_ANALYZE.out.mutations, helperFiles(['conbase_tsv_to_consensus_tsv.py']))

    emit:
    mutations = CONBASE_ANALYZE.out.mutations
    normalized = CONBASE_NORMALIZE.out
    html = CONBASE_ANALYZE.out.html
    pdf = CONBASE_ANALYZE.out.pdf
}

workflow REPLAY_CONBASE {
    take:
    stats

    main:
    CONBASE_FROM_JSON(stats,
                     helperFiles(['Params.py', 'washu.patch'], 'assets/conbase'),
                     helperFiles(['prepare_conbase.py'])[0])
    ANALYZE_CALLS(stats, CONBASE_FROM_JSON.out.configured)

    emit:
    normalized = ANALYZE_CALLS.out.normalized
}
