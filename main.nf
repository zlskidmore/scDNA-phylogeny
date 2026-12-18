include { CONBASE_NORMALIZE } from './modules/conbase/normalize'

include { GERMLINE_HAPLOTYPECALLER } from './modules/germline/haplotypecaller'

def donorId() {
    if (!params.donor_id || !(params.donor_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error 'Provide --donor_id starting with a letter or digit, using letters, digits, dots, underscores or hyphens.'
    }
    return params.donor_id.toString()
}

workflow CONBASE {
    donor = donorId()
    if (!params.mutations) {
        error 'Provide --mutations pointing to single_cell_mutations.tsv'
    }

    mutations = file(params.mutations, checkIfExists: true, glob: false)
    CONBASE_NORMALIZE(tuple(donor, mutations))
}

workflow GERMLINE {
    donor = donorId()
    if (!params.cram || !params.fasta) {
        error 'Provide --cram and --fasta with their adjacent indexes'
    }

    chromosomes = params.chromosomes.toString().split(',', -1).collect { it.trim() }
    if (!chromosomes.every { it ==~ /chr([1-9]|1[0-9]|2[0-2]|X|Y)/ } ||
        chromosomes.toSet().size() != chromosomes.size()) {
        error 'Choose distinct chromosomes from chr1 to chr22, chrX and chrY'
    }

    cram = file(params.cram, checkIfExists: true, glob: false)
    fasta = file(params.fasta, checkIfExists: true, glob: false)
    sample = tuple(donor, cram, file("${cram}.crai", checkIfExists: true))
    reference = tuple(fasta, file("${fasta}.fai", checkIfExists: true),
                      file("${fasta.parent}/${fasta.baseName}.dict", checkIfExists: true))

    GERMLINE_HAPLOTYPECALLER(sample, reference, Channel.fromList(chromosomes))
}

workflow {
    CONBASE()
}
