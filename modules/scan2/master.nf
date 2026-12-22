// SCAN2 keeps the same Snakemake rules on both backends.
process START_SCAN2 {
    tag "$donor"
    publishDir "${params.outdir}/scan2", mode: 'copy', overwrite: true, saveAs: { n ->
        task.ext.curated && (n == 'scan2_objects.path') ? null : n
    }

    input:
    val donor
    tuple val(ids), path(bams, stageAs: 'cells/*'), path(bais, stageAs: 'cells/*')
    tuple val(normal_id), path(normal), path(normal_bai)
    tuple path(fasta), path(fai), path(dict)
    path 'resources'
    val execution
    path 'scan2_worker.sh'
    path(precalled, stageAs: 'precalled/*')

    output:
    path 'analysis/call_mutations/*/scan2_object.rda', emit: objects
    path 'object_names.txt', emit: names
    path 'scan2_objects.path', emit: checkpoint

    script:
    def setup = ''
    def limit = execution.mode == 'lsf' ? '"$SCAN2_JOB_LIMIT"' : execution.limit
    def schedulerArgs
    if (execution.mode == 'lsf') {
        if (!task.ext.scan2_cluster) error 'Missing SCAN2 cluster submission template'
        setup = """
        command -v bsub >/dev/null || { echo 'Nested bsub unavailable in master' >&2; exit 1; }
        unset LSF_DOCKER_PORTS
        export LSF_DOCKER_NETWORK=host LSF_DOCKER_IPC=host LSF_DOCKER_VOLUMES="\$SCAN2_MOUNTS"
        """
        def memory = task.ext.scan2_pregenotype_mem_mb
        if (!(memory?.toString() ==~ /[1-9][0-9]*/)) error 'Invalid SCAN2 pregenotype memory (MB)'
        schedulerArgs = '--cluster "' + task.ext.scan2_cluster + '"' +
            ' --snakemake-args " --set-resources pregenotype:mem_mb=' + memory + '"'
    } else {
        // SCAN2 forwards --joblimit as --jobs. Give local Snakemake the same core budget.
        schedulerArgs = '--snakemake-args " --cores ' + execution.limit + '"'
    }
    """
    set -eo pipefail
    test -s resources/common_all_20180418.vcf
    test -s resources/common_all_20180418.vcf.idx
    test -s resources/all_sequences.6Mbp.bed
    test -s resources/genetic_map_hg38_withX.txt.gz
    test -d resources/eagle_1000g_panel
    printf '%s\\n' "\$PWD"/cells/*.bam > cells.list
    ${setup}
    export SCAN2_GATK_MODE="${params.scan2_gatk}"
    bash scan2_worker.sh "\$PWD" analysis ${limit} \\
        "\$PWD/${normal}" "\$PWD/cells.list" "\$PWD/${fasta}" "\$PWD/resources" ${schedulerArgs}
    for obj in analysis/call_mutations/*/scan2_object.rda; do
        test -s "\$obj" || exit 1
        basename "\$(dirname "\$obj")"
    done | LC_ALL=C sort > object_names.txt
    diff <(printf '%s\\n' ${ids.join(' ')} | LC_ALL=C sort) object_names.txt
    echo "\$PWD/analysis/call_mutations" > scan2_objects.path
    """
}
