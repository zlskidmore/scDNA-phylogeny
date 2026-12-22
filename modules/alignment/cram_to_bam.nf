process CRAM_TO_BAM {
    tag "${sample_id}"
    publishDir "${params.outdir}/alignment", mode: 'copy', overwrite: true, saveAs: { n -> task.ext.curated ? null : n }

    input:
    tuple val(sample_id), path(cram), path(crai)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(sample_id), path("${sample_id}.bam"), path("${sample_id}.bam.bai"), emit: bam

    script:
    threads = task.cpus - 1
    """
    samtools view -@ ${threads} -T "${fasta}" -b -o "${sample_id}.bam" "${cram}"
    samtools index -@ ${threads} "${sample_id}.bam"
    samtools quickcheck -v "${sample_id}.bam"
    """
}
