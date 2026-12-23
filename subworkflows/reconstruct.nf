include { CONSENSUS_OR } from '../modules/consensus/or'
include { SCAN2_NORMALIZE } from '../modules/scan2/rescue'
include { BUILD_DEPTHS } from '../modules/sequoia/matrices'
include { SEQUOIA_TREE } from '../modules/sequoia/tree'
include { phylogenyMode; helperFiles; requiredFile } from './inputs'
include { COUNT_SITES } from './recount'
include { VARIANT_ASSIGNMENT; RECOUNT_BULK_SITES } from './variant_assignment'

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
    // The CLI can supply "false" as a string, while JSON supplies a boolean.
    if (!(params.variant_assignment.toString() in ['true', 'false'])) {
        error 'Expected true or false for --variant_assignment'
    }
    mode = phylogenyMode()
    assign = params.variant_assignment.toString().toBoolean()

    // Only approved site sets enter the phylogeny. OR calls are independent.
    requests = hcSites.map { sitesFile -> tuple('hc4k', sitesFile) }
        .mix(conbaseSites.map { sitesFile -> tuple('conbase', sitesFile) },
             scanSites.map { sitesFile -> tuple('scan2', sitesFile) })
    COUNT_SITES(requests, cells, tuple(ref[0],ref[1]))
    paired = COUNT_SITES.out.paired
    cb = paired.filter { row -> row[0] == 'conbase' }.map { _label, sites, counts -> tuple(sites, counts) }
    hc = paired.filter { row -> row[0] == 'hc4k' }.map { _label, sites, counts -> tuple(sites, counts) }
    sc = paired.filter { row -> row[0] == 'scan2' }.map { _label, sites, counts -> tuple(sites, counts) }
    SCAN2_NORMALIZE(donor, scanSites, sc.map { _sites, counts -> counts },
        helperFiles(['sam_counts_to_var_presence.py', 'sam_var_presence_to_consensus_tsv.py']))
    CONSENSUS_OR(donor, conbaseCalls, hcCalls, SCAN2_NORMALIZE.out.calls,
        requiredFile('samplesheet'), helperFiles(['consensus_or.py']))
    // Both consumers use the same per-cell recount, even when sites overlap.
    if (assign || mode == 'allcallers') {
        RECOUNT_BULK_SITES(bulk, cells, tuple(ref[0], ref[1]))
    }
    if (mode == 'allcallers') {
        evidence = RECOUNT_BULK_SITES.out.evidence
    } else if (mode == 'exclude_bulk') {
        evidence = bulk.map { sites -> tuple(sites, sites) }
    } else {
        evidence = tuple([], [])
    }
    BUILD_DEPTHS(donor, cb, hc, sc, evidence,
        helperFiles(['build_sequoia_nr_nv_from_counts.py', 'merge_and_exclude_sequoia_inputs.py', 'check_depths.py']))
    SEQUOIA_TREE(donor, BUILD_DEPTHS.out.matrices, helperFiles(['check_depths.py'])[0])

    if (assign) {
        tree = SEQUOIA_TREE.out.tree.map { dir ->
            dir.resolve("${donor}_fresh_${mode}_snv_for_MPBoot.fa.treefile")
        }
        VARIANT_ASSIGNMENT(donor, tree, cb, hc, sc, RECOUNT_BULK_SITES.out.evidence)
    }
}
