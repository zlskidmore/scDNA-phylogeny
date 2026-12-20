include { COUNT_INTERVALS; BAM_READCOUNT } from '../modules/consensus/recount'
include { HC_NORMAL_ANNOTATION as ANNOTATE_MT9 } from '../modules/haplotypecaller/normal_annotation'

workflow ANNOTATE_HC_NORMAL {
    take:
    donor
    mt9
    normal
    reference

    main:
    COUNT_INTERVALS(mt9.map { sites -> tuple('hc_mt9', sites) })
    alignment = normal.map { id, bam, bai -> tuple([cell_id: 'normal'], bam, bai) }
    BAM_READCOUNT(COUNT_INTERVALS.out.combine(alignment), reference)
    raw = BAM_READCOUNT.out.map { label, brc -> brc }
    ANNOTATE_MT9(donor, mt9, normal, raw, reference)

    emit:
    annotated = ANNOTATE_MT9.out.annotated
}
