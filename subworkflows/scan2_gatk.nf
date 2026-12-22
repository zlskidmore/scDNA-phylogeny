include { SCAN2_GATK_SCATTER } from '../modules/scan2/gatk_scatter'
include { SCAN2_GATK_GATHER } from '../modules/scan2/gatk_gather'

// SCAN2 numbers non-comment BED rows from one and calls inclusive GATK intervals.
def scanRegions(bed) {
    def regions = []
    def lastEnd = [:]
    bed.eachLine { line ->
        if (!line.startsWith('#')) {
            def fields = line.split('\t')
            if (fields.size() < 3 || !(fields[0] ==~ /[A-Za-z0-9_.-]+/) ||
                !fields[1].isInteger() || !fields[2].isInteger()) error "Invalid SCAN2 BED row: ${line}"
            def chrom = fields[0]
            def start = fields[1] as int
            def end = fields[2] as int
            if (start < (lastEnd[chrom] ?: 0) || end <= start ||
                (lastEnd.containsKey(chrom) && regions[-1].split(':')[0] != chrom)) {
                error "Overlapping or out-of-order SCAN2 BED row: ${line}"
            }
            lastEnd[chrom] = end
            regions << "${chrom}:${start + 1}-${end}"
        }
    }
    if (!regions) error 'Empty SCAN2 regions BED'
    return regions
}

workflow SCAN2_GATK_CALLS {
    take:
    cells
    normal
    reference
    resources

    main:
    regions = scanRegions(resources.resolve('all_sequences.6Mbp.bed'))
    chunks = (1..regions.size()).toList()
    if (params.scan2_chunk != null) {
        if (!(params.scan2_chunk.toString() ==~ /[1-9][0-9]*/) || (params.scan2_chunk as int) > regions.size()) {
            error "Choose --scan2_chunk between 1 and ${regions.size()}"
        }
        chunks = [params.scan2_chunk as int]
    }
    db = resources.resolve('common_all_20180418.vcf')
    dbFiles = tuple(file(db, checkIfExists: true), file("${db}.idx", checkIfExists: true))

    // Match the sample-key order of SCAN2's serialized bam_map, including the normal.
    alignments = cells.combine(normal).map { ids, bams, indexes, normalId, bam, bai ->
        def names = ids + [(params.normal_sample ?: normalId).toString()]
        def paths = bams + [bam]
        def bais = indexes + [bai]
        if (names.toSet().size() != names.size() || !names.every { cellId -> cellId ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/ })
            error 'Expected distinct SCAN2 sample IDs including the normal'
        if (paths*.name.toSet().size() != paths.size() || paths.any { inputFile -> inputFile.name.contains("'") })
            error 'Expected distinct SCAN2 BAM basenames without single quotes'
        def order = names.indices.toList().sort { a,b -> names[a] <=> names[b] }
        tuple(order.collect { pos -> names[pos] }, order.collect { pos -> paths[pos] }, order.collect { pos -> bais[pos] })
    }.first()

    jobs = channel.fromList(chunks).flatMap { i -> [1,60].collect { mq -> tuple(mq, i, regions[i-1]) } }
    SCAN2_GATK_SCATTER(jobs, alignments, reference, dbFiles)
    ordered = SCAN2_GATK_SCATTER.out.groupTuple().map { mq, numbers, vcfs, indexes ->
        def order = numbers.indices.toList().sort { a,b -> numbers[a] <=> numbers[b] }
        if (order.collect { pos -> numbers[pos] } != chunks) error "Incomplete SCAN2 shards for MQ${mq}"
        tuple(mq, order.collect { pos -> vcfs[pos] }, order.collect { pos -> indexes[pos] })
    }
    SCAN2_GATK_GATHER(ordered, reference)

    emit:
    files = SCAN2_GATK_GATHER.out.flatMap { _mq, vcf, idx -> [vcf, idx] }.collect().map { paths ->
        if (paths.size() != 4) error 'Expected both SCAN2 VCFs and indexes'
        paths.sort { inputFile -> inputFile.name }
    }
}
