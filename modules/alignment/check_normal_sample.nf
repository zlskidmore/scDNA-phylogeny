process CHECK_NORMAL_SAMPLE {
    tag "$expected"

    input:
    path alignment
    val expected

    output:
    val expected

    script:
    if (!(expected ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) error 'Invalid normal sample ID'
    """
    set -o pipefail
    samtools view -H "${alignment}" | awk -F '\\t' -v expected="${expected}" '
        \$1 == "@RG" {
            groups++
            samples = 0
            for (i=2; i<=NF; i++) if (\$i ~ /^SM:/) {
                samples++
                if (substr(\$i,4) != expected) {
                    print "Unexpected normal read group sample: " substr(\$i,4) > "/dev/stderr"
                    bad = 1
                }
            }
            if (samples != 1) bad = 1
        }
        END {
            if (!groups || bad) {
                print "Expected SM:" expected " in every normal read group. Check --normal_sample." > "/dev/stderr"
                exit 1
            }
        }'
    """
}
