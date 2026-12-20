include { SC_HAPLOTYPECALLER } from '../modules/haplotypecaller/call'
include { helperFiles; requiredFile } from './inputs'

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
        calls = cells.map { meta, bam, bai -> savedGvcf(dir, meta) }
    } else {
        SC_HAPLOTYPECALLER(cells, ref, helperFiles(['check_gvcf.sh']))
        calls = SC_HAPLOTYPECALLER.out.gvcf
    }

    emit:
    calls
}
