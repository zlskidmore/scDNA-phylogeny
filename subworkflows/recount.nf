include { CHECK_RECOUNT } from '../modules/consensus/check_recount'
include { helperFiles } from './inputs'
include { COUNT_INTERVALS; BAM_READCOUNT; COUNT_TABLES } from '../modules/consensus/recount'

workflow COUNT_SITES {
    take:
    requests
    cells
    reference

    main:
    COUNT_INTERVALS(requests, helperFiles(['count_intervals.py']))
    // Each cell is recounted once per distinct caller site list.
    BAM_READCOUNT(COUNT_INTERVALS.out.combine(cells), reference)
    grouped = BAM_READCOUNT.out.groupTuple()
    COUNT_TABLES(COUNT_INTERVALS.out.join(grouped, failOnMismatch: false),
        helperFiles(['sam_brc_to_table.py']))

    // Channel closure during finish can leave either join unmatched. Check
    // completeness in a task so a mismatch cannot abort unrelated work.
    matched = requests.join(COUNT_TABLES.out, failOnMismatch: false)
    CHECK_RECOUNT(requests.map { it[0] }.toList(),
        cells.map { it[0].cell_id }.toList(),
        grouped.map { label, files -> tuple(label, files.collect { it.baseName }) }.toList(),
        COUNT_TABLES.out.map { it[0] }.toList())
    verified = matched.combine(CHECK_RECOUNT.out).map { label, sites, dir, ok -> tuple(label, sites, dir) }

    emit:
    paired = verified
    counts = verified.map { label, sites, dir -> tuple(label, dir) }
}
