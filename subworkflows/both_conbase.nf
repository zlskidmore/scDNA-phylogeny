include { helperFiles } from './inputs'
include { CONBASE_STATS; CONBASE_STATS as HET_STATS } from '../modules/conbase/stats'
include { CONBASE_ANALYZE; CONBASE_ANALYZE as HET_ANALYZE } from '../modules/conbase/analyze'
include { CONBASE_NORMALIZE } from '../modules/conbase/normalize'
include { ALL_HET_MARKERS; CONBASE_HET_SITES } from '../modules/conbase/markers'

workflow BOTH_CONBASE {
    take:
    prepared
    cells
    normal
    dbsnp_sites
    hets
    reference

    main:
    configured = prepared.map { id, dir, _manifest, _names ->
        tuple(id, dir)
    }

    // Consensus uses dbSNP-restricted markers.
    CONBASE_STATS(prepared, cells, normal, dbsnp_sites, reference)
    CONBASE_ANALYZE(CONBASE_STATS.out.stats, configured)
    CONBASE_NORMALIZE(CONBASE_ANALYZE.out.mutations, helperFiles(['conbase_tsv_to_consensus_tsv.py']))

    // The historical phylogeny uses the distinct all-heterozygote call set.
    ALL_HET_MARKERS(hets)
    HET_STATS(prepared, cells, normal, ALL_HET_MARKERS.out, reference)
    HET_ANALYZE(HET_STATS.out.stats, configured)
    CONBASE_HET_SITES(HET_ANALYZE.out.mutations)

    emit:
    calls = CONBASE_NORMALIZE.out.map { _id, tsv -> tsv }
    het_sites = CONBASE_HET_SITES.out
}
