include { START_SCAN2 } from '../modules/scan2/master'
include { SCAN2_RESCUE; SCAN2_SITES } from '../modules/scan2/rescue'
include { helperFiles; requiredFile } from './inputs'
include { PREPARE_NORMAL_BAM } from './prepare_normal_bam'
include { READ_SAMPLESHEET } from './read_samplesheet'
include { SCAN2_GATK_CALLS } from './scan2_gatk'

def scanExecution() {
    if (!(params.scan2_gatk in ['native', 'nextflow'])) error 'Use --scan2_gatk native or nextflow'
    if (params.scan2_chunk != null) error '--scan2_chunk is restricted to -entry SCAN2_GATK'
    def profiles = workflow.profile.tokenize(',')
    if (profiles.contains('scan2_docker')) {
        if (profiles.contains('washu')) error 'Choose one SCAN2 execution profile'
        if (!(params.scan2_local_cpus?.toString() ==~ /[1-9][0-9]*/)) {
            error 'Specify a positive integer for --scan2_local_cpus'
        }
        return [mode: 'local', limit: params.scan2_local_cpus as int]
    }
    if (!profiles.contains('washu')) error 'Use -profile washu or -profile scan2_docker for raw SCAN2'
    if (!(params.scan2_joblimit?.toString() ==~ /[1-9][0-9]*/)) {
        error 'Specify --scan2_joblimit for the nested SCAN2 scheduler'
    }
    def mounts = System.getenv('LSF_DOCKER_VOLUMES')?.trim()
    if (!mounts || !(mounts ==~ /[A-Za-z0-9_ .:\/-]+/) || System.getenv('LSF_DOCKER_NETWORK') != 'host' || System.getenv('LSF_DOCKER_IPC') != 'host') {
        error 'SCAN2 master requires WashU shared mounts and host network and IPC settings'
    }
    return [mode: 'lsf']
}

def scanCohort(metadata, bams, indexes) {
    if (bams.any { inputFile -> !inputFile.name.endsWith('.bam') || inputFile.name.contains(' ') })
        error 'Use .bam filenames without spaces for the raw SCAN2 worker'
    if (bams.collect { inputFile -> inputFile.name }.toSet().size() != bams.size())
        error 'SCAN2 needs unique BAM filenames'
    tuple(metadata.collect { sampleMeta -> sampleMeta.sample_id }, bams, indexes)
}

workflow SCAN2_INPUTS {
    take:
    donor

    main:
    READ_SAMPLESHEET(requiredFile('samplesheet'), donor)
    cells = READ_SAMPLESHEET.out.cells.toList().map { rows ->
        scanCohort(rows.collect { row -> row[0] }, rows.collect { row -> row[1] }, rows.collect { row -> row[2] })
    }
    PREPARE_NORMAL_BAM(donor, params.normal_bam, params.cram, params.fasta)
    emit:
    cohort = cells
    normal = PREPARE_NORMAL_BAM.out.bam
}

workflow RUN_SCAN2 {
    take:
    donor
    cells
    normal
    ref
    resources
    execution

    main:
    if (params.scan2_gatk == 'nextflow') {
        SCAN2_GATK_CALLS(cells, normal, ref, resources)
        vcfs = SCAN2_GATK_CALLS.out.files
    } else {
        vcfs = []
    }
    START_SCAN2(donor, cells, normal, ref, resources, execution, helperFiles(['scan2_worker.sh'])[0], vcfs)

    emit:
    objects = START_SCAN2.out.objects
}

workflow SCAN2_CALLS {
    take:
    donor
    cohort
    normal
    ref

    main:
    scanCells = cohort.map { _id, metadata, bams, indexes ->
        scanCohort(metadata, bams, indexes)
    }
    labels = scanCells.map { ids, _bams, _indexes -> ids.toSorted() }
    if (params.scan2_objects) {
        objectRoot = requiredFile('scan2_objects')
        objects = labels.map { ids ->
            savedObjects(objectRoot, ids)
        }
    } else {
        RUN_SCAN2(donor, scanCells, normal, ref, requiredFile('scan2_resources'), scanExecution())
        objects = RUN_SCAN2.out.objects.map { paths -> paths.sort { objectFile -> objectFile.parent.name } }
    }
    SCAN2_RESCUE(donor, objects, labels)
    SCAN2_SITES(SCAN2_RESCUE.out.rescued, helperFiles(['sam_extract_scan2_wrescue_sites.py']))

    emit:
    sites = SCAN2_SITES.out.sites
}

def savedObjects(root, ids) {
    ids.collect { id ->
        def obj = file("${root}/${id}/scan2_object.rda", checkIfExists: true, glob: false)
        if (!obj.isFile() || !obj.size()) error "Empty SCAN2 object for ${id}"
        obj
    }
}
