def excludeBulk() {
    // CLI values may be strings even when the JSON equivalent is a boolean.
    def value = params.exclude_bulk.toString()
    if (!(value in ['true', 'false'])) error 'Expected true or false for --exclude_bulk'
    return value.toBoolean()
}

def primaryChromosomes() {
    (1..22).collect { number -> 'chr' + number } + ['chrX', 'chrY']
}

def donorId() {
    if (!params.donor_id || !(params.donor_id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error 'Provide --donor_id starting with a letter or digit, using letters, digits, dots, underscores or hyphens.'
    }
    return params.donor_id.toString()
}

def dbsnpReference() {
    if (!params.dbsnp) {
        error 'Provide --dbsnp pointing to the compressed common dbSNP VCF with an adjacent .tbi'
    }
    def vcf = file(params.dbsnp, checkIfExists: true, glob: false)
    return tuple(vcf, file("${vcf}.tbi", checkIfExists: true, glob: false))
}

def requiredFile(key) {
    if (!params[key]) error "Provide --${key}"
    return file(params[key], checkIfExists: true, glob: false)
}

def callerCounts(label) {
    return tuple(requiredFile(label + '_sites'), requiredFile(label + '_counts'))
}

def referenceFiles() {
    def fasta = requiredFile('fasta')
    tuple(fasta, file("${fasta}.fai", checkIfExists: true, glob: false),
          file("${fasta.parent}/${fasta.baseName}.dict", checkIfExists: true, glob: false))
}

def mt9Limits() {
    def limits = [:]
    ['tumor_depth', 'normal_depth', 'tumor_vaf', 'normal_vaf'].each { field ->
        def key = 'hc_mt9_max_' + field
        def value = params[key]?.toString()
        if (field.endsWith('depth')) {
            if (!(value ==~ /[1-9][0-9]*/)) error "Provide a positive integer for --${key}"
        } else if (!value?.isBigDecimal() || value.toBigDecimal() < 0 || value.toBigDecimal() > 1) {
            error "Provide a fraction from 0 to 1 for --${key}"
        }
        limits[field] = value
    }
    return limits
}

def recountReference() {
    def fasta = requiredFile('fasta')
    tuple(fasta, file("${fasta}.fai", checkIfExists: true, glob: false))
}

// A checkout path is part of Nextflow's default file hash. Snapshot only small
// repository helpers under work/, keeping identical inputs stable across worktrees.
def helperFiles(names, folder = 'bin') {
    names.collect { name ->
        def source = file("${projectDir}/${folder}/${name}", checkIfExists: true, glob: false)
        def content = java.nio.file.Files.readAllBytes(source)
        def digest = java.security.MessageDigest.getInstance('SHA-256').digest(content).encodeHex().toString()
        def dir = java.nio.file.Files.createDirectories(workflow.workDir.resolve('.helpers').resolve(digest))
        def target = dir.resolve(name)
        if (!java.nio.file.Files.exists(target)) {
            def tmp = java.nio.file.Files.createTempFile(dir, 'copy-', '.tmp')
            try {
                java.nio.file.Files.write(tmp, content)
                java.nio.file.Files.move(tmp, target)
            } catch (java.nio.file.FileAlreadyExistsException _ignored) {
                // A concurrent launch may have staged the identical helper first.
                java.nio.file.Files.deleteIfExists(tmp)
            } catch (Throwable failure) {
                java.nio.file.Files.deleteIfExists(tmp)
                throw failure
            }
        }
        if (!Arrays.equals(content, java.nio.file.Files.readAllBytes(target)))
            error "Helper snapshot differs from ${name}: ${target}"
        target
    }
}
