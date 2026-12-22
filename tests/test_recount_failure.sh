#!/usr/bin/env bash
# Local synthetic recount. Simulate a late SCAN2 site list and a failed readcount.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cp -R "$repo"/{nextflow.config,conf,modules,subworkflows,bin} .
echo 'executor.cpus = 4' >> nextflow.config
touch ref.fa ref.fa.fai A.bam A.bam.bai B.bam B.bam.bai
printf 'CHROM\tPOS\tREF\tALT\nchr1\t2\tA\tC\n' > sites.tsv
sed 's|/bin/bam-readcount|mock-count|' modules/consensus/recount.nf > mock.nf
mv mock.nf modules/consensus/recount.nf
cat > bin/mock-count <<'EOF'
#!/usr/bin/env bash
if [[ ${FAIL_COUNT:-0} == 1 && ${!#} == A.bam ]]; then
    sleep 2
    echo 'Synthetic readcount failure' >&2
    exit 1
fi
printf 'chr1\t2\tA\t6\tN\tA:4\tC:2\n'
EOF
chmod +x bin/mock-count
cat > check.nf <<'EOF'
include { COUNT_SITES } from './subworkflows/recount'
include { CHECK_RECOUNT } from './modules/consensus/check_recount'

process LONG_JOB {
    output:
    val 'scan2'
    script:
    """
    sleep 9
    touch "$launchDir/survived"
    """
}

workflow RUN {
    labels = channel.of('hc4k','conbase')
    late = params.cancel ? LONG_JOB() : channel.of('scan2')
    requests = labels.mix(late).map { label -> tuple(label, file('sites.tsv')) }
    cells = channel.of('A','B').map { id ->
        tuple([cell_id:id], file("${id}.bam"), file("${id}.bam.bai"))
    }
    COUNT_SITES(requests, cells, tuple(file('ref.fa'),file('ref.fa.fai')))
    COUNT_SITES.out.paired.view { label, sites, dir -> "paired $label $sites.name $dir.name" }
    COUNT_SITES.out.counts.view { label, dir -> "counts $label $dir.name" }
}

workflow BULK {
    requests = channel.value(tuple('hc_bulk',file('sites.tsv')))
    cells = channel.of('A','B').map { id ->
        tuple([cell_id:id], file("${id}.bam"), file("${id}.bam.bai"))
    }
    COUNT_SITES(requests, cells, tuple(file('ref.fa'),file('ref.fa.fai')))
    COUNT_SITES.out.counts.view { label, dir -> "counts $label $dir.name" }
}

workflow MISSING {
    CHECK_RECOUNT(['hc4k','scan2'], ['A'], [['hc4k',['A']]], ['hc4k'])
}

workflow DUPLICATE {
    CHECK_RECOUNT(['hc4k'], ['A','B'], [['hc4k',['A','A']]], ['hc4k'])
}
workflow {
    if (params.entry == 'RUN') RUN()
    else if (params.entry == 'BULK') BULK()
    else if (params.entry == 'MISSING') MISSING()
    else if (params.entry == 'DUPLICATE') DUPLICATE()
    else error "Unknown --entry: ${params.entry}"
}
EOF
run() { nextflow run check.nf -ansi-log false --entry "$@"; }
run RUN --cancel false > success.log 2>&1 || { cat success.log; exit 1; }
for label in hc4k conbase scan2; do
    grep -Fxq "paired $label sites.tsv $label" success.log
    grep -Fxq "counts $label $label" success.log
    for id in A B; do test -s "results/counts/$label/$id.counts"; done
done
run BULK > bulk.log 2>&1 || { cat bulk.log; exit 1; }
grep -Fxq 'counts hc_bulk hc_bulk' bulk.log
for entry in MISSING DUPLICATE; do
    if run "$entry" > invalid.log 2>&1; then exit 1; fi
    grep -q 'Incomplete or duplicate recount' invalid.log || { cat invalid.log; exit 1; }
done
echo "env.FAIL_COUNT = '1'" >> nextflow.config
if run RUN --cancel true > cancel.log 2>&1; then exit 1; fi
grep -q 'Synthetic readcount failure' cancel.log || { cat cancel.log; exit 1; }
awk '/Finishing pending tasks/ { draining=1 }
     /Task completed.*name: RUN:LONG_JOB.*exit: 0/ && draining { survived=1 }
     END { exit !survived }' .nextflow.log || { grep -E 'LONG_JOB|Finishing pending' .nextflow.log; exit 1; }
if grep -Eq 'Join mismatch|Killing running tasks' .nextflow.log; then exit 1; fi
test -f survived
echo 'Recount checks passed'
