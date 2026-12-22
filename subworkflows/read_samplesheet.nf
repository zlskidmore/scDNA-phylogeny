workflow READ_SAMPLESHEET {
    take:
    sheet
    donor

    main:
    cells = channel.fromPath(sheet, checkIfExists: true, glob: false)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if (row.donor_id != donor || !row.cell_type || !row.bam ||
                !(row.cell_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || row.cell_id == 'BULK') {
                error "Check donor_id, cell_id, cell_type and bam for cell ${row.cell_id}"
            }
            def sample = row.sample_id ?: row.cell_id
            if (!(sample ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) error 'Invalid alignment sample ID'
            def meta = [donor_id: donor, cell_id: row.cell_id, cell_type: row.cell_type, sample_id: sample]
            def bam = file(row.bam, checkIfExists: true, glob: false)
            def bai = file("${bam}.bai", checkIfExists: true, glob: false)
            tuple(meta, bam, bai)
        }
        .toList()
        .flatMap { rows ->
            if (!rows || rows.collect { row -> row[0].cell_id }.toSet().size() != rows.size() ||
                rows.collect { row -> row[0].sample_id }.toSet().size() != rows.size() ||
                rows.collect { row -> row[1] }.toSet().size() != rows.size()) {
                error 'Expected a nonempty sheet with unique cell IDs and BAM paths'
            }
            rows
        }

    emit:
    cells
}
