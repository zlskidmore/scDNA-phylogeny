include { COUNT_INTERVALS; BAM_READCOUNT; COUNT_TABLES } from '../modules/consensus/recount'

workflow COUNT_SITES {
    take:
    requests
    cells
    reference

    main:
    COUNT_INTERVALS(requests)
    // Each cell is recounted once per distinct caller site list.
    BAM_READCOUNT(COUNT_INTERVALS.out.combine(cells), reference)
    grouped = BAM_READCOUNT.out.groupTuple()
    COUNT_TABLES(COUNT_INTERVALS.out.join(grouped, failOnMismatch: true))

    emit:
    counts = COUNT_TABLES.out
}
