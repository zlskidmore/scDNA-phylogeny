#!/usr/bin/env bash
# Synthetic Nextflow tests. Use local execution even when loading WashU directives.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cp -R "$repo"/{main.nf,nextflow.config,conf,modules,subworkflows,bin,assets} .
mkdir -p mocks resources/eagle_1000g_panel counts
touch normal.bam normal.bam.bai ref.fa ref.fa.fai ref.dict cell.bam cell.bam.bai
for f in common_all_20180418.vcf common_all_20180418.vcf.idx all_sequences.6Mbp.bed genetic_map_hg38_withX.txt.gz; do
    echo stub > "resources/$f"
done
cat > local.config <<'EOF'
process.executor = 'local'
executor.cpus = 4
EOF
cat > mocks/bsub <<'EOF'
#!/bin/bash
exit 99
EOF
cat > mocks/samtools <<'EOF'
#!/bin/bash
printf '@RG\tID:rg1\tSM:demo_normal\n@RG\tID:rg2\tSM:demo_normal\n'
EOF
chmod +x mocks/*
export PATH="$PWD/mocks:$PATH"
export LSF_DOCKER_VOLUMES=/tmp:/tmp LSF_DOCKER_NETWORK=host LSF_DOCKER_IPC=host
cat > scan2_worker.sh <<'EOF'
set -eu
[[ "$3" = 100 && "$LSF_DOCKER_VOLUMES" = */tmp:/tmp* ]] || exit 1
mkdir -p analysis/call_mutations/A
echo stub > analysis/call_mutations/A/scan2_object.rda
EOF
# Replace only the external tool in the temporary copy.
cat > mocks/gatk <<'EOF'
#!/bin/bash
set -eu
while [[ "$1" != -O ]]; do shift; done
if [[ "$2" == *chr1.* && "$HC_HEAP" == 3g ]]; then
    echo java.lang.OutOfMemoryError >&2
    exit 1
fi
echo "$HC_HEAP" > "$2"
touch "$2.tbi"
EOF
chmod +x mocks/gatk
sed -i.bak "s|/gatk/gatk |$PWD/mocks/gatk |" modules/germline/haplotypecaller.nf
cat > check.nf <<'EOF'
include { START_SCAN2 } from './modules/scan2/master'
include { scanExecution } from './subworkflows/scan2'
include { CHECK_NORMAL_SAMPLE } from './modules/alignment/check_normal_sample'
include { GERMLINE_HAPLOTYPECALLER } from './modules/germline/haplotypecaller'
workflow {
    if (nextflow.Global.session.config.process.executor != 'local') error 'Local executor required'
    ref = tuple(file('ref.fa'),file('ref.fa.fai'),file('ref.dict'))
    normal = tuple('demo', file('normal.bam'),file('normal.bam.bai'))
    CHECK_NORMAL_SAMPLE(normal[1], params.normal_sample ?: 'demo_normal')
    checked = CHECK_NORMAL_SAMPLE.out.map { normal }
    GERMLINE_HAPLOTYPECALLER(checked, ref, channel.of('chr1','chr2'))
    cells = tuple(['A'],[file('cell.bam')],[file('cell.bam.bai')])
    START_SCAN2('demo', cells, checked, ref, file('resources'), scanExecution(), file('scan2_worker.sh'), [])
}
EOF
check() {
    nextflow -c local.config run check.nf -profile washu -ansi-log false "$@"
}
check -with-trace first.txt > first.log 2>&1 || { tail -40 first.log; exit 1; }
grep -q 'Execution is retried' first.log
bin/scdna-status > retry.status
grep -q 'COMPLETED WITH RETRIES' retry.status || { cat retry.status; exit 1; }
if grep -q 'FAILED' retry.status; then exit 1; fi
grep -qx 6g results/germline/demo.chr1.hc.vcf.gz
grep -qx 3g results/germline/demo.chr2.hc.vcf.gz
sed -i.bak 's/\[3,6,12\]/[4,8,12]/' conf/washu.config
export LSF_DOCKER_VOLUMES="/tmp:/tmp /var:/var"
check -resume --scan2_joblimit 25 > resume.log 2>&1 || { tail -40 resume.log; exit 1; }
grep -q 'Cached process > START_SCAN2' resume.log
test "$(grep -c 'Cached process > GERMLINE_HAPLOTYPECALLER' resume.log)" = 2 || { tail -15 resume.log; exit 1; }
if check --normal_sample incorrect > mismatch.log 2>&1; then exit 1; fi
grep -q 'Unexpected normal read group sample' mismatch.log
if grep -Eq 'Submitted process > (START_SCAN2|GERMLINE_HAPLOTYPECALLER)' mismatch.log; then exit 1; fi

# Check the real single-cell command with a stand-in JVM on the local executor.
printf 'donor_id,cell_id,cell_type,bam,sample_id\ndemo,A,HSC,%s/cell.bam,libA\n' "$PWD" > cells.csv
printf '@SQ\tSN:chr1\tLN:100\n' > ref.dict
cat > mocks/java <<'EOF'
#!/bin/bash
set -eu
if [[ "$*" == *HaplotypeCaller* ]]; then
    if [[ "$*" == *region.bed* ]]; then
        [[ "$*" == *"--native-pair-hmm-threads 2"* && "$*" == *"-Xmx16g"* ]] || exit 1
    else
        [[ "$*" != *"--native-pair-hmm-threads"* && "$*" == *"-Xmx24g"* ]] || exit 1
    fi
    while [[ "$1" != -O ]]; do shift; done
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tlibA\n' | gzip > "$2"
elif [[ "$*" == *GatherVcfs* ]]; then
    cp part.0.g.vcf.gz A.hc.g.vcf.gz
else
    echo index > "${!#}.tbi"
fi
EOF
chmod +x mocks/java
sed -i.bak "s|    java |    $PWD/mocks/java |" modules/haplotypecaller/{call,gather}.nf
for mode in whole scatter; do
    nextflow -c local.config run main.nf -profile washu --entry HAPLOTYPECALLER -ansi-log false \
        --fasta "$PWD/ref.fa" --samplesheet cells.csv --donor_id demo --sc_hc_mode "$mode" \
        --outdir "$mode" > "$mode.log" 2>&1 || { tail -30 "$mode.log"; exit 1; }
    test -s "$mode/haplotypecaller/gvcf/A.hc.g.vcf.gz"
done

# Verify the FULL entry actually gates expensive branches on the SM check.
cp scan2_worker.sh bin/scan2_worker.sh
touch other.bam other.bam.bai db.vcf.gz db.vcf.gz.tbi bulk.tsv tumor.bam tumor.bam.bai blacklist.bed
printf 'demo,B,HSC,%s/other.bam,libB\n' "$PWD" >> cells.csv
cat > bin/prepare_conbase.py <<'PY'
from pathlib import Path
Path('conbase').mkdir()
for name in ('Params.py', 'cell_names.txt', 'bam_path_file.run.tsv'):
    Path(name).touch()
PY
if nextflow -c local.config run main.nf --entry FULL -profile washu -ansi-log false \
    --donor_id demo --normal_bam "$PWD/normal.bam" --normal_sample wrong --samplesheet cells.csv \
    --tumor_bam tumor.bam --hc_mt9_blacklist blacklist.bed \
    --hc_mt9_max_tumor_depth 150 --hc_mt9_max_normal_depth 100 \
    --hc_mt9_max_tumor_vaf 0.5 --hc_mt9_max_normal_vaf 0.08 \
    --bulk_sites bulk.tsv --fasta "$PWD/ref.fa" --dbsnp db.vcf.gz \
    --scan2_resources "$PWD/resources" > full.log 2>&1; then exit 1; fi
grep -q 'Unexpected normal read group sample' full.log || { tail -25 full.log; exit 1; }
if grep -Eq 'Submitted process > .*(START_SCAN2|GERMLINE_HAPLOTYPECALLER|SC_HAPLOTYPECALLER)' full.log; then exit 1; fi

# An unexplained kill should let active work finish, without an automatic retry.
cat > finish.nf <<'EOF'
process LONG_JOB {
  output:
  path 'finished'
  script:
  """
  touch "$launchDir/started"
  sleep 5
  touch "$launchDir/survived" finished
  """
}
process SC_HAPLOTYPECALLER {
  script:
  """
  for i in {1..10}; do [[ -f "$launchDir/started" ]] && break; sleep 1; done
  echo 'Not a memory failure' >&2
  exit 137
  """
}
workflow {
    if (nextflow.Global.session.config.process.executor != 'local') error 'Local only'
    LONG_JOB()
    SC_HAPLOTYPECALLER()
}
EOF
if nextflow -c local.config run finish.nf -ansi-log false -profile washu > result 2>&1; then exit 1; fi
grep -q 'Finishing pending tasks' result
test -f survived
if grep -q 'Execution is retried' result; then exit 1; fi
