include { helperFiles } from './inputs'
include { COUNT_INTERVALS; BAM_READCOUNT } from '../modules/consensus/recount'
include { HC_NORMAL_ANNOTATION as ANNOTATE_MT9 } from '../modules/haplotypecaller/normal_annotation'

workflow ANNOTATE_HC_NORMAL {
    take:
    donor
    mt9
    normal
    reference

    main:
    COUNT_INTERVALS(mt9.map { sites -> tuple('hc_mt9', sites) }, helperFiles(['count_intervals.py']))
    alignment = normal.map { _id, bam, bai -> tuple([cell_id: 'normal'], bam, bai) }
    BAM_READCOUNT(COUNT_INTERVALS.out.combine(alignment), reference)
    raw = BAM_READCOUNT.out.map { _label, brc -> brc }
    ANNOTATE_MT9(donor, mt9, normal, raw, reference, helperFiles(['hc_normal_annotation.py']))

    emit:
    annotated = ANNOTATE_MT9.out.annotated
}
