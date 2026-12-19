// WashU only. SCAN2's own Snakemake scheduler submits the child jobs.
process START_SCAN2 {
    tag "$donor"
    publishDir "${params.outdir}/scan2", mode: 'copy'

    input:
    val donor
    tuple val(ids), path(bams, stageAs: 'cells/*'), path(bais, stageAs: 'cells/*')
    tuple val(normal_id), path(normal), path(normal_bai)
    tuple path(fasta), path(fai), path(dict)
    path 'resources'
    val limit
    val mounts

    output:
    path 'analysis/call_mutations/*/scan2_object.rda', emit: objects
    path 'object_names.txt', emit: names

    script:
    """
    set -eo pipefail
    test -s resources/common_all_20180418.vcf
    test -s resources/common_all_20180418.vcf.idx
    test -s resources/all_sequences.6Mbp.bed
    test -s resources/genetic_map_hg38_withX.txt.gz
    test -d resources/eagle_1000g_panel
    printf '%s\\n' "\$PWD"/cells/*.bam > cells.list
    bash "${projectDir}/bin/scan2_worker.sh" "\$PWD" analysis ${limit} \\
        "\$PWD/${normal}" "\$PWD/cells.list" "\$PWD/${fasta}" "\$PWD/resources" \\
        "${mounts}" 'gru4/scan2v1.1_a2@sha256:03f9c29f94d5b750941c575531bbab5195df805c26abe28406036c9596cfaee6'
    find analysis/call_mutations -mindepth 2 -maxdepth 2 -name scan2_object.rda -size +0c -printf '%h\\n' \\
        | sed 's|.*/||' | LC_ALL=C sort > object_names.txt
    diff <(printf '%s\\n' ${ids.join(' ')} | LC_ALL=C sort) object_names.txt
    """
}
