include { helperFiles } from './inputs'
include { HC_CANDIDATE_SITES } from '../modules/haplotypecaller/candidate_sites'
include { HC_COMBINE; HC_GENOTYPE; HC_SNPS; HC_FILTER; HC_PASS; HC_SUBTRACT; HC_COMPRESS; HC_NORMALIZE } from '../modules/haplotypecaller/joint'

workflow JOINT_HC {
    take:
    donor
    calls
    reference
    normal

    main:
    // A cancelled scatter can close without releasing a cohort. Avoid emitting
    // an empty list that would raise a second error while other tasks finish.
    collected = calls.collect(flat: false)
    sampleMap = collected.map { rows ->
        rows.collect { meta, _g, _idx -> "${meta.sample_id ?: meta.cell_id}:${meta.cell_id}" }.sort()
    }
    cohort = collected.map { rows ->
        if (rows.size() < 2) error 'Joint calling needs at least two distinct cells'
        def ordered = rows.toSorted { row -> row[0].cell_id }
        tuple(donor, ordered.collect { row -> row[1] }, ordered.collect { row -> row[2] },
              ordered.collect { row -> row[0].sample_id ?: row[0].cell_id })
    }
    HC_COMBINE(cohort, reference, helperFiles(['check_gvcf.sh']))
    HC_GENOTYPE(HC_COMBINE.out, reference)
    HC_SNPS(HC_GENOTYPE.out)
    HC_FILTER(HC_SNPS.out)
    HC_PASS(HC_FILTER.out)
    HC_SUBTRACT(HC_PASS.out, normal)
    HC_COMPRESS(HC_SUBTRACT.out)
    HC_NORMALIZE(donor, HC_COMPRESS.out.vcf, sampleMap,
        helperFiles(['hc_cohort_p21_filter_to_tsv.py', 'filter_hc_historical_primary_chroms.py']))
    HC_CANDIDATE_SITES(donor, HC_COMPRESS.out.vcf,
        helperFiles(['hc_candidate_sites.py', 'hc_cohort_p21_filter_to_tsv.py', 'filter_hc_historical_primary_chroms.py']))

    emit:
    calls_tsv = HC_NORMALIZE.out.calls
    candidates = HC_CANDIDATE_SITES.out.candidates
    candidate_sites = HC_CANDIDATE_SITES.out.sites
}
