include { COUNT_SITES } from './recount'
include { helperFiles } from './inputs'
include { BULK_CELL_PRESENCE } from '../modules/consensus/bulk_presence'
include { HISTORICAL_MERGE } from '../modules/consensus/historical'
include { ASSIGN_VARIANTS } from '../modules/sequoia/assign_variants'

// The sites come from bulk calls, but the evidence comes from individual cells.
workflow RECOUNT_BULK_SITES {
    take:
    donor
    sites
    cells
    reference

    main:
    COUNT_SITES(sites.map { path -> tuple('bulk', path) }, cells, reference)
    counts = COUNT_SITES.out.paired.map { _label, variants, tables -> tuple(variants, tables) }
    BULK_CELL_PRESENCE(donor, counts, helperFiles(['sam_counts_to_var_presence.py'])[0])

    emit:
    matrix = BULK_CELL_PRESENCE.out.matrix
}

workflow VARIANT_ASSIGNMENT {
    take:
    donor
    tree
    cb
    hc
    sc
    bulkMatrix

    main:
    HISTORICAL_MERGE(donor, cb, hc, sc, bulkMatrix,
        helperFiles(['sam_counts_to_var_presence.py', 'rebuild_merged_varpresence.py']))
    // Keep the four sources separate. The concatenated table loses source identity.
    ASSIGN_VARIANTS(donor, tree, bulkMatrix, HISTORICAL_MERGE.out.matrices,
        helperFiles(['assign_variants.R'])[0])

    emit:
    assignments = ASSIGN_VARIANTS.out.assignments
}
