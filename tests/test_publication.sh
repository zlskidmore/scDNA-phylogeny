#!/usr/bin/env bash
# Exercise publication with real process definitions and synthetic tool outputs.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cp -R "$repo"/{nextflow.config,conf,modules} .
mkdir mocks
touch sample.cram sample.crai ref.fa ref.fai ref.dict in.vcf.gz in.vcf.gz.tbi
cat > mocks/samtools <<'EOF'
#!/bin/bash
case "$1" in
    view) echo synthetic > demo.bam ;;
    index) touch demo.bam.bai ;;
    quickcheck) test -s demo.bam ;;
esac
EOF
cat > mocks/bcftools <<'EOF'
#!/bin/bash
case "$1" in
    view) while [[ "$1" != -o ]]; do shift; done; touch "$2" ;;
    index) touch "$3.tbi" ;;
    query) echo demo_normal ;;
esac
EOF
chmod +x mocks/*
echo "process.beforeScript = 'export PATH=$PWD/mocks:\$PATH'" > mock.config
cat > check.nf <<'EOF'
include { CRAM_TO_BAM } from './modules/alignment/cram_to_bam'
include { GERMLINE_FILTER_DEPTH } from './modules/germline/filter_depth'
workflow CHECK {
    CRAM_TO_BAM(tuple('demo', file('sample.cram'), file('sample.crai')),
        tuple(file('ref.fa'), file('ref.fai'), file('ref.dict')))
    CRAM_TO_BAM.out.bam.view { id, bam, index -> "received ${bam.text.trim()}" }
    GERMLINE_FILTER_DEPTH(tuple('demo', file('in.vcf.gz'), file('in.vcf.gz.tbi')))
}
workflow FULL {
    CHECK()
}
workflow {
    if (params.entry == 'CHECK') CHECK()
    else if (params.entry == 'FULL') FULL()
    else error "Unknown --entry: ${params.entry}"
}
EOF
run_check() {
    nextflow -c mock.config run check.nf -ansi-log false --entry "$1" --outdir "$2" "${@:3}" 2>&1 | tee "$2.log"
    grep -q 'received synthetic' "$2.log"
    test -f "$2/germline/demo_normal.snps.pass.dp6.vcf.gz"
    test -f "$2/germline/demo_normal.snps.pass.dp6.vcf.gz.tbi"
}
run_check FULL curated
test ! -e curated/alignment/demo.bam
test ! -e curated/germline/demo_normal.snps.pass.vcf.gz
run_check FULL verbose -resume --publish_intermediates
grep -q 'Cached process > .*CRAM_TO_BAM' verbose.log
run_check CHECK standalone
for dir in verbose standalone; do
    test -s "$dir/alignment/demo.bam"
    test -f "$dir/alignment/demo.bam.bai"
    test -f "$dir/germline/demo_normal.snps.pass.vcf.gz"
done
