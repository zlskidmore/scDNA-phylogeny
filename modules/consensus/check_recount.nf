process CHECK_RECOUNT {
    executor 'local'

    input:
    val labels
    val cells
    val groups
    val tables

    output:
    val verified

    exec:
    def observedLabels = groups.collect { row -> row[0] }
    if (!labels || labels.toSet().size() != labels.size() ||
        labels.toSorted() != observedLabels.toSorted() ||
        labels.toSorted() != tables.toSorted()) {
        throw new IllegalStateException("Incomplete or duplicate recount labels. Expected ${labels}, received groups ${observedLabels} and tables ${tables}")
    }
    groups.each { label, observed ->
        if (!cells || cells.toSet().size() != cells.size() || cells.toSorted() != observed.toSorted()) {
            throw new IllegalStateException("Incomplete or duplicate recount cells for ${label}. Expected ${cells}, received ${observed}")
        }
    }
    verified = true
}
