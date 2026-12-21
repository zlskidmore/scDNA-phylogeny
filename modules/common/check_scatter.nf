// Validate the full set in a task governed by errorStrategy 'finish'.
// A channel closure during cancellation must not raise an operator error.
process CHECK_SCATTER {
    executor 'local'
    input:
    val expected
    val observed

    output:
    val verified

    exec:
    if (!expected || expected.toSorted() != observed.toSorted()) {
        throw new IllegalStateException("Incomplete or duplicate scatter outputs. Expected ${expected}, received ${observed}")
    }
    verified = true
}
