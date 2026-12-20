include { GERMLINE_CONCAT_VCF } from '../modules/germline/concat_vcf'
include { primaryChromosomes } from './inputs'

workflow GATHER_GERMLINE {
    take:
    calls

    main:
    primary = primaryChromosomes()
    ordered = calls.groupTuple().map { donor, chromosomes, vcfs, indexes ->
        if (chromosomes.size() != primary.size() || !chromosomes.containsAll(primary)) {
            error "Expected one VCF per primary chromosome for ${donor}"
        }
        // Apply the same permutation to both lists, regardless of task finish order.
        positions = primary.collect { chromosomes.indexOf(it) }
        tuple(donor, positions.collect { vcfs[it] }, positions.collect { indexes[it] })
    }
    GERMLINE_CONCAT_VCF(ordered)

    emit:
    normal = GERMLINE_CONCAT_VCF.out.normal
}
