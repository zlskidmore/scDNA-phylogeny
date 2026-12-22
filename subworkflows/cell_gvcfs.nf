include { CHECK_SCATTER } from '../modules/common/check_scatter'
include { SC_HAPLOTYPECALLER } from '../modules/haplotypecaller/call'
include { SC_GATHER_GVCFS } from '../modules/haplotypecaller/gather'
include { helperFiles; requiredFile; primaryChromosomes } from './inputs'

// Only adjacent non-primary sequences may share a shard without breaking gather order.
def cellRegions(dict) {
    def primary = primaryChromosomes()
    def regions = []
    def seen = [] as Set
    dict.eachLine { line ->
        if (line.startsWith('@SQ\t')) {
            def fields = line.split('\t')
            def name = fields.find { field -> field.startsWith('SN:') }?.substring(3)
            def length = fields.find { field -> field.startsWith('LN:') }?.substring(3)
            if (!name || !(length ==~ /[1-9][0-9]*/) || !seen.add(name))
                error "Invalid reference dictionary entry: ${line}"
            def single = name in primary
            if (single || !regions || regions[-1].primary) {
                regions << [number: regions.size(), primary: single, bed: []]
            }
            regions[-1].bed << "${name}\t0\t${length}".toString()
        }
    }
    if (!regions || seen.intersect(primary as Set).isEmpty())
        error 'Expected chr-prefixed primary chromosomes in the reference dictionary'
    return regions
}

def savedGvcf(dir, meta) {
    def g = file("${dir}/${meta.cell_id}.hc.g.vcf.gz", checkIfExists: true, glob: false)
    def idx = file("${g}.tbi", checkIfExists: true, glob: false)
    if (!g.isFile() || !idx.isFile() || !g.size() || !idx.size())
        error "Invalid GVCF or index for ${meta.cell_id}"
    tuple(meta, g, idx)
}

workflow CELL_GVCFS {
    take:
    cells
    ref

    main:
    if (params.gvcf_dir) {
        dir = requiredFile('gvcf_dir')
        calls = cells.map { meta, _bam, _bai -> savedGvcf(dir, meta) }
    } else {
        if (!(params.sc_hc_mode in ['scatter', 'whole']))
            error 'Choose --sc_hc_mode scatter or whole'
        scatter = params.sc_hc_mode == 'scatter'
        regions = scatter ? cellRegions(ref[2]) : [[number: 0, bed: []]]
        helpers = helperFiles(['check_gvcf.sh'])
        jobs = cells.combine(channel.fromList(regions))
        SC_HAPLOTYPECALLER(jobs, ref, helpers)
        if (scatter) {
            ordered = SC_HAPLOTYPECALLER.out.gvcf
                .groupTuple(size: regions.size())
                .map { meta, numbers, files, indexes ->
                    if (numbers.sort(false) != regions*.number)
                        error "Incomplete or duplicate GVCF shards for ${meta.cell_id}"
                    def order = regions.collect { region -> numbers.indexOf(region.number) }
                    tuple(meta, order.collect { pos -> files[pos] }, order.collect { pos -> indexes[pos] })
                }
            SC_GATHER_GVCFS(ordered, helpers)
            generated = SC_GATHER_GVCFS.out.gvcf
        } else {
            generated = SC_HAPLOTYPECALLER.out.gvcf.map { meta, _number, gvcf, index ->
                tuple(meta, gvcf, index)
            }
        }

        // Both calling modes can close with partial results during cancellation.
        // Release GVCFs only after a task has verified the complete cell set.
        expectedIds = cells.map { row -> row[0].cell_id }.toList()
        observedIds = generated.map { row -> row[0].cell_id }.toList()
        CHECK_SCATTER(expectedIds, observedIds)
        calls = generated.combine(CHECK_SCATTER.out).map { meta, gvcf, index, _ok ->
            tuple(meta, gvcf, index)
        }
    }

    emit:
    calls
}
