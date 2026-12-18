include { CONBASE_NORMALIZE } from './modules/conbase/normalize'

workflow {
    if (!params.donor_id || !(params.donor_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error 'Provide --donor_id starting with a letter or digit, using letters, digits, dots, underscores or hyphens.'
    }
    if (!params.mutations) {
        error 'Provide --mutations pointing to single_cell_mutations.tsv'
    }

    mutations = file(params.mutations, checkIfExists: true, glob: false)
    CONBASE_NORMALIZE(tuple(params.donor_id, mutations))
}
