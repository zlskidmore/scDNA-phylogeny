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

    emit:
    matrices = BUILD_DEPTHS.out.matrices
}
