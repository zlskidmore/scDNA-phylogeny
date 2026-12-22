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
    expectedLabels = requests.map { label, _sites -> label }.toList()
    expectedCells = cells.map { meta, _bam, _index -> meta.cell_id }.toList()
    observedCells = grouped.map { label, files ->
        tuple(label, files.collect { countFile -> countFile.baseName })
    }.toList()
    tableLabels = COUNT_TABLES.out.map { label, _dir -> label }.toList()
    CHECK_RECOUNT(expectedLabels, expectedCells, observedCells, tableLabels)

    verified = matched.combine(CHECK_RECOUNT.out).map { label, sites, dir, _ok -> tuple(label, sites, dir) }

    emit:
    paired = verified
    counts = verified.map { label, _sites, dir -> tuple(label, dir) }
}
