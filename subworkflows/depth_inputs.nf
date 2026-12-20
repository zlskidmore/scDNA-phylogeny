include { HISTORICAL_MERGE } from '../modules/consensus/historical'
include { BUILD_DEPTHS } from '../modules/sequoia/matrices'
include { helperFiles; requiredFile; callerCounts } from './inputs'

workflow DEPTH_INPUTS {
    take:
    donor

    main:
    cb = callerCounts('conbase')
    hc = callerCounts('hc4k')
    sc = callerCounts('scan2')
    BUILD_DEPTHS(donor, cb, hc, sc, tuple(requiredFile('bulk_nr'), requiredFile('bulk_nv')),
        helperFiles(['build_sequoia_nr_nv_from_counts.py', 'merge_and_exclude_sequoia_inputs.py', 'check_depths.py']))
    if (params.bulk_presence) {
        HISTORICAL_MERGE(donor, cb, hc, sc, requiredFile('bulk_presence'),
            helperFiles(['sam_counts_to_var_presence.py', 'rebuild_merged_varpresence.py']))
    }

    emit:
    matrices = BUILD_DEPTHS.out.matrices
}
