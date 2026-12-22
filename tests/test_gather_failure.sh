#!/usr/bin/env bash
# Synthetic partial scatters on Nextflow's local executor. No real callers or data.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cp -R "$repo"/{nextflow.config,conf,modules,subworkflows,bin} .
touch ref.fa ref.fa.fai a.bam a.bam.bai normal.vcf.gz
printf '@SQ\tSN:chr1\tLN:10\n@SQ\tSN:chr2\tLN:20\n' > ref.dict
mkdir mocks
cat > mocks/java <<'EOF'
#!/bin/bash
set -eu
if [[ "$*" == *IndexFeatureFile* ]]; then
    echo index > "${!#}.tbi"
elif [[ "$*" == *part.0.g.vcf.gz* ]]; then
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n' | gzip > part.0.g.vcf.gz
else
    sleep 2
    echo 'Synthetic shard failure' >&2
    exit 1
fi
EOF
cat > mocks/bcftools <<'EOF'
#!/bin/bash
set -eu
case "$1" in
    concat) echo combined > demo_normal.vcf.gz ;;
    index) touch demo_normal.vcf.gz.tbi ;;
esac
EOF
chmod +x mocks/*
echo "process.beforeScript = 'export PATH=$PWD/mocks:\$PATH'" >> nextflow.config
echo 'executor.cpus = 4' >> nextflow.config
cat > check.nf <<'EOF'
include { CELL_GVCFS } from './subworkflows/cell_gvcfs'
include { JOINT_HC } from './subworkflows/haplotypecaller'
include { GATHER_GERMLINE } from './subworkflows/gather_germline'
include { primaryChromosomes } from './subworkflows/inputs'
include { CHECK_SCATTER } from './modules/common/check_scatter'

process LONG_JOB {
    script:
    """
    sleep 8
    touch "$launchDir/survived"
    """
}

workflow CANCEL {
    LONG_JOB()
    ref = tuple(file('ref.fa'), file('ref.fa.fai'), file('ref.dict'))
    meta = [donor_id:'demo',cell_id:'A',sample_id:'A']
    CELL_GVCFS(channel.of(tuple(meta,file('a.bam'),file('a.bam.bai'))),ref)
    JOINT_HC('demo', CELL_GVCFS.out.calls, ref, file('normal.vcf.gz'))
}

workflow MISSING_CELL {
    CHECK_SCATTER(['A','B','C'], ['A','C'])
}

workflow GERMLINE {
    chrs = primaryChromosomes().reverse()
    if (params.chromosomes) chrs = chrs.drop(1)
    calls = channel.fromList(chrs).map { chr ->
        tuple('demo',chr,file("${chr}.vcf.gz"),file("${chr}.vcf.gz.tbi"))
    }
    GATHER_GERMLINE(calls)
}
workflow {
    if (params.entry == 'CANCEL') CANCEL()
    else if (params.entry == 'MISSING_CELL') MISSING_CELL()
    else if (params.entry == 'GERMLINE') GERMLINE()
    else error "Unknown --entry: ${params.entry}"
}
EOF
for chr in {1..22} X Y; do touch "chr$chr.vcf.gz" "chr$chr.vcf.gz.tbi"; done
run() { nextflow run check.nf -ansi-log false --entry "$@"; }
run GERMLINE > complete.log 2>&1 || { cat complete.log; exit 1; }
test -s results/germline/demo_normal.vcf.gz
if run GERMLINE --chromosomes incomplete > partial.log 2>&1; then exit 1; fi
if run MISSING_CELL > missing.log 2>&1; then exit 1; fi
for log in partial.log missing.log; do
    grep -q 'Incomplete or duplicate scatter outputs' "$log" || { cat "$log"; exit 1; }
done
run CANCEL -with-trace failed.txt > cancel.log 2>&1 &
pid=$!
for i in {1..60}; do
    if grep -q 'Finishing pending tasks' cancel.log; then break; fi
    if ! kill -0 "$pid" 2>/dev/null; then break; fi
    sleep 0.5
done
bin/scdna-status > during.status
if wait "$pid"; then exit 1; fi
bin/scdna-status > after.status
grep -q 'FINISHING AFTER FAILURE' during.status || { cat cancel.log during.status; exit 1; }
grep -q ' FAILED$' <(head -1 after.status)
test -f survived
grep -q 'Synthetic shard failure' cancel.log
grep -q 'SC_HAPLOTYPECALLER .*COMPLETED' failed.txt
if grep -Eq 'Incomplete or duplicate|Joint calling needs|Submitted process > .*SC_GATHER_GVCFS' cancel.log; then exit 1; fi
