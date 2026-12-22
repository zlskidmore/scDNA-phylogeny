include { CHECK_SCATTER } from '../modules/common/check_scatter'
include { GERMLINE_CONCAT_VCF } from '../modules/germline/concat_vcf'
include { primaryChromosomes } from './inputs'

workflow GATHER_GERMLINE {
    take:
    calls

    main:
    primary = primaryChromosomes()
    CHECK_SCATTER(primary, calls.map { row -> row[1] }.toList())
    ordered = calls.groupTuple(size: primary.size()).combine(CHECK_SCATTER.out)
        .map { donor, chromosomes, vcfs, indexes, _ok ->
            if (chromosomes.size() != primary.size() || !chromosomes.containsAll(primary)) {
                error "Expected one VCF per primary chromosome for ${donor}"
            }
            // Apply the same permutation to both lists, regardless of task finish order.
            def positions = primary.collect { chromosome -> chromosomes.indexOf(chromosome) }
            tuple(donor, positions.collect { pos -> vcfs[pos] }, positions.collect { pos -> indexes[pos] })
        }
    GERMLINE_CONCAT_VCF(ordered)

    emit:
    normal = GERMLINE_CONCAT_VCF.out.normal
}
