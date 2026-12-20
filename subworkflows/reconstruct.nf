include { HISTORICAL_MERGE } from '../modules/consensus/historical'
include { CONSENSUS_OR } from '../modules/consensus/or'
include { SCAN2_NORMALIZE } from '../modules/scan2/rescue'
include { BUILD_DEPTHS } from '../modules/sequoia/matrices'
include { SEQUOIA_TREE } from '../modules/sequoia/tree'
include { helperFiles; requiredFile } from './inputs'
include { COUNT_SITES } from './recount'

workflow RECONSTRUCT {
    take:
    donor
    cells
    ref
    bulk
    hcSites
    conbaseSites
    scanSites
    conbaseCalls
    hcCalls

    main:
    // Only approved site sets enter the phylogeny. OR calls are independent.
    requests = hcSites.map { tuple('hc4k', it) }
        .mix(conbaseSites.map { tuple('conbase', it) },
             scanSites.map { tuple('scan2', it) })
    COUNT_SITES(requests, cells, tuple(ref[0],ref[1]))
    paired = requests.join(COUNT_SITES.out.counts, failOnMismatch: true, failOnDuplicate: true)
    cb = paired.filter { it[0] == 'conbase' }.map { label, sites, counts -> tuple(sites, counts) }
    hc = paired.filter { it[0] == 'hc4k' }.map { label, sites, counts -> tuple(sites, counts) }
    sc = paired.filter { it[0] == 'scan2' }.map { label, sites, counts -> tuple(sites, counts) }
    SCAN2_NORMALIZE(donor, scanSites, sc.map { sites, counts -> counts },
        helperFiles(['sam_counts_to_var_presence.py', 'sam_var_presence_to_consensus_tsv.py']))
    CONSENSUS_OR(donor, conbaseCalls, hcCalls, SCAN2_NORMALIZE.out.calls,
        helperFiles(['consensus_or.py']))
    if (params.bulk_presence) {
        HISTORICAL_MERGE(donor, cb, hc, sc, requiredFile('bulk_presence'),
            helperFiles(['sam_counts_to_var_presence.py', 'rebuild_merged_varpresence.py']))
    }
    BUILD_DEPTHS(donor, cb, hc, sc, bulk.map { sites -> tuple(sites, sites) },
        helperFiles(['build_sequoia_nr_nv_from_counts.py', 'merge_and_exclude_sequoia_inputs.py', 'check_depths.py']))
    SEQUOIA_TREE(donor, BUILD_DEPTHS.out.matrices, helperFiles(['check_depths.py'])[0])
}
