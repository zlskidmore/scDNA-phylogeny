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
    if (!params.samplesheet || !params.conbase_dir) {
        error 'Provide --samplesheet and --conbase_dir'
    }
    source = ['bin', 'data', 'README.md', 'LICENSE.md'].collect { name ->
        file("${params.conbase_dir}/${name}", checkIfExists: true, glob: false)
    }
    READ_SAMPLESHEET(params.samplesheet, donor)
    cohort = READ_SAMPLESHEET.out.cells.toList().map { rows ->
        if (rows.size() < 2 || rows.collect { it[0].cell_id }.toSet().size() != rows.size()) {
            error 'Conbase requires at least two cells with unique cell IDs'
        }
        if (rows.collect { it[1] }.toSet().size() != rows.size()) {
            error 'Each cell must have a distinct BAM path'
        }
        tuple(donor, rows.collect { it[0] }, rows.collect { it[1] }, rows.collect { it[2] })
    }
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    CONBASE_PREPARE(cohort, PREPARE_NORMAL_BAM.out.bam, source)

    emit:
    prepared = CONBASE_PREPARE.out.prepared
    cells = cohort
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
    configured = PREPARE_CALLER.out.prepared.map { id, dir, manifest, names ->
        tuple(id, [dir.resolve('bin'), dir.resolve('data')])
    }
}

workflow ANALYZE_CALLS {
    take:
    stats
    configured

    main:
    CONBASE_ANALYZE(stats, configured)
    CONBASE_NORMALIZE(CONBASE_ANALYZE.out.mutations)

    emit:
    mutations = CONBASE_ANALYZE.out.mutations
    normalized = CONBASE_NORMALIZE.out
    html = CONBASE_ANALYZE.out.html
    pdf = CONBASE_ANALYZE.out.pdf
}
