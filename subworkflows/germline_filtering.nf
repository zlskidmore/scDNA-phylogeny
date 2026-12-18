include { GERMLINE_FILTER_VARIANTS } from '../modules/germline/filter_variants'
include { GERMLINE_FILTER_DEPTH } from '../modules/germline/filter_depth'

workflow GERMLINE_FILTERING {
    take:
    normal

    main:
    GERMLINE_FILTER_VARIANTS(normal)
    GERMLINE_FILTER_DEPTH(GERMLINE_FILTER_VARIANTS.out.filtered)

    emit:
    passed = GERMLINE_FILTER_DEPTH.out.passed
    depth = GERMLINE_FILTER_DEPTH.out.depth
}
