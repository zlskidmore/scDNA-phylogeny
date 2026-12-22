include { CRAM_TO_BAM } from '../modules/alignment/cram_to_bam'

workflow PREPARE_NORMAL_BAM {
    take:
    donor_id
    bam_path
    cram_path
    fasta_path

    main:
    sample_id = "${donor_id}_normal"
    if (bam_path && cram_path) error 'Choose either --normal_bam or --cram'
    if (bam_path) {
        existing = file(bam_path, checkIfExists: true, glob: false)
        bai = file("${existing}.bai", checkIfExists: true, glob: false)
        alignment = channel.value(tuple(sample_id, existing, bai))
    } else {
        if (!cram_path || !fasta_path) {
            error 'Provide --normal_bam or both --cram and --fasta'
        }
        cram = file(cram_path, checkIfExists: true, glob: false)
        fasta = file(fasta_path, checkIfExists: true, glob: false)
        sample = tuple(sample_id, cram, file("${cram}.crai", checkIfExists: true, glob: false))
        reference = tuple(fasta, file("${fasta}.fai", checkIfExists: true, glob: false),
                          file("${fasta.parent}/${fasta.baseName}.dict", checkIfExists: true, glob: false))
        CRAM_TO_BAM(sample, reference)
        alignment = CRAM_TO_BAM.out.bam
    }

    emit:
    bam = alignment
}
