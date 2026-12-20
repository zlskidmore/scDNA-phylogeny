include { COUNT_SITES } from './recount'
include { CRAM_TO_BAM } from '../modules/alignment/cram_to_bam'

// Reuse the prepared normal. Only a tumor supplied as CRAM needs conversion here.
workflow COUNT_HC_BULK {
    take:
    donor
    sites
    normal
    reference

    main:
    if ((params.tumor_bam && params.tumor_cram) || (!params.tumor_bam && !params.tumor_cram)) {
        error 'Supply exactly one of --tumor_bam and --tumor_cram'
    }
    if (params.normal_bam && params.cram) error 'Choose either --normal_bam or --cram'
    tumorId = "${donor}_tumor"
    inputPath = file(params.tumor_bam ?: params.tumor_cram, checkIfExists: true, glob: false)
    if (inputPath == file(params.normal_bam ?: params.cram, glob: false)) {
        error 'Tumor and normal must use different alignments'
    }
    if (params.tumor_bam) {
        bai = file("${inputPath}.bai", checkIfExists: true, glob: false)
        tumor = Channel.value(tuple(tumorId, inputPath, bai))
    } else {
        crai = file("${inputPath}.crai", checkIfExists: true, glob: false)
        fasta = reference[0]
        dict = file("${fasta.parent}/${fasta.baseName}.dict", checkIfExists: true, glob: false)
        CRAM_TO_BAM(tuple(tumorId, inputPath, crai), tuple(fasta, reference[1], dict))
        tumor = CRAM_TO_BAM.out.bam
    }

    // COUNT_SITES uses cell_id as the output basename. Keep roles independent of task order.
    tumors = tumor.map { id, bam, bai -> tuple([cell_id: 'tumor'], bam, bai) }
    normals = normal.map { id, bam, bai -> tuple([cell_id: 'normal'], bam, bai) }
    requests = sites.map { path -> tuple('hc_bulk', path) }
    COUNT_SITES(requests, tumors.mix(normals), reference)

    emit:
    counts = COUNT_SITES.out.counts
}
