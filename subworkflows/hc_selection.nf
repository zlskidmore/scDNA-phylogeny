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
    runMt9 = [params.hc_mt9_blacklist, params.hc_mt9_max_tumor_depth, params.hc_mt9_max_normal_depth,
              params.hc_mt9_max_tumor_vaf, params.hc_mt9_max_normal_vaf].any { limit -> limit != null }
    if (runMt9 && !params.tumor_bam && !params.tumor_cram)
        error 'MT9 in FULL requires --tumor_bam or --tumor_cram'
    if (!runMt9 && !params.hc_annotated && !params.hc4k_sites)
        error 'Provide --hc_annotated, --hc4k_sites or configure MT9 generation'
    if (runMt9) {
        mask = requiredFile('hc_mt9_blacklist')
        limits = mt9Limits()
    }
    CELL_GVCFS(cells, ref)
    JOINT_HC(donor, CELL_GVCFS.out.calls, ref, normalVcf)
    if (params.tumor_bam || params.tumor_cram) {
        COUNT_HC_BULK(donor, JOINT_HC.out.candidate_sites, normal, tuple(ref[0], ref[1]))
        bulkCounts = COUNT_HC_BULK.out.counts.map { _label, dir ->
            tuple(dir.resolve('tumor.counts'), dir.resolve('normal.counts'))
        }
        BUILD_HC_MASTER_TABLE(donor, JOINT_HC.out.candidates, bulkCounts,
            helperFiles(['hc_master_table.py']))
        if (runMt9) {
            SELECT_MT9(donor, BUILD_HC_MASTER_TABLE.out.table, mask, limits,
                helperFiles(['hc_mt9.py', 'hc_master_table.py']))
        }
    }
    // Preserve the existing checkpoint priority when replaying a historical run.
    if (params.hc4k_sites && !params.hc_annotated) {
        hcSites = channel.value(requiredFile('hc4k_sites'))
    } else {
        if (params.hc_annotated) {
            annotated = requiredFile('hc_annotated')
        } else {
            ANNOTATE_HC_NORMAL(donor, SELECT_MT9.out.table, normal, tuple(ref[0], ref[1]))
            annotated = ANNOTATE_HC_NORMAL.out.annotated
        }
        SELECT_HC4K(donor, annotated, helperFiles(['hc4k.py']))
        hcSites = SELECT_HC4K.out.sites
    }

    emit:
    sites = hcSites
    calls = JOINT_HC.out.calls_tsv
}
