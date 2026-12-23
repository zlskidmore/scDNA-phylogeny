include { BUILD_DEPTHS } from '../modules/sequoia/matrices'
include { phylogenyMode; helperFiles; requiredFile; callerCounts } from './inputs'

workflow DEPTH_INPUTS {
    take:
    donor

    main:
    cb = callerCounts('conbase')
    hc = callerCounts('hc4k')
    sc = callerCounts('scan2')
    mode = phylogenyMode()
    if (mode == 'allcallers') {
        evidence = callerCounts('bulk')
    } else if (mode == 'exclude_bulk') {
        evidence = tuple(requiredFile('bulk_nr'), requiredFile('bulk_nv'))
    } else {
        evidence = tuple([], [])
    }
    BUILD_DEPTHS(donor, cb, hc, sc, evidence,
        helperFiles(['build_sequoia_nr_nv_from_counts.py', 'merge_and_exclude_sequoia_inputs.py', 'check_depths.py']))

    emit:
    matrices = BUILD_DEPTHS.out.matrices
}
