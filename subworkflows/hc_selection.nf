include { SELECT_HC4K } from '../modules/haplotypecaller/hc4k'
include { HC_MASTER_TABLE as BUILD_HC_MASTER_TABLE } from '../modules/haplotypecaller/master_table'
include { HC_MT9 as SELECT_MT9 } from '../modules/haplotypecaller/mt9'
include { CELL_GVCFS } from './cell_gvcfs'
include { JOINT_HC } from './haplotypecaller'
include { COUNT_HC_BULK } from './hc_bulk_counts'
include { ANNOTATE_HC_NORMAL } from './hc_normal_annotation'
include { helperFiles; requiredFile; mt9Limits } from './inputs'

workflow HC_SELECTION {
    take:
    donor
    cells
    normal
    ref
    normalVcf

    main:
    mask = requiredFile('hc_mt9_blacklist')
    limits = mt9Limits()
    CELL_GVCFS(cells, ref)
    JOINT_HC(donor, CELL_GVCFS.out.calls, ref, normalVcf)

    COUNT_HC_BULK(donor, JOINT_HC.out.candidate_sites, normal, tuple(ref[0], ref[1]))
    bulkCounts = COUNT_HC_BULK.out.counts.map { _label, dir ->
        tuple(dir.resolve('tumor.counts'), dir.resolve('normal.counts'))
    }
    BUILD_HC_MASTER_TABLE(donor, JOINT_HC.out.candidates, bulkCounts,
        helperFiles(['hc_master_table.py']))
    SELECT_MT9(donor, BUILD_HC_MASTER_TABLE.out.table, mask, limits,
        helperFiles(['hc_mt9.py', 'hc_master_table.py']))
    ANNOTATE_HC_NORMAL(donor, SELECT_MT9.out.table, normal, tuple(ref[0], ref[1]))
    SELECT_HC4K(donor, ANNOTATE_HC_NORMAL.out.annotated, helperFiles(['hc4k.py']))

    emit:
    sites = SELECT_HC4K.out.sites
    calls = JOINT_HC.out.calls_tsv
}
