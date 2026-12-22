#!/usr/bin/env bash
# Local DSL2 smoke test for replay identity mapping and an empty caller.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cp -R "$repo"/{nextflow.config,conf,modules,subworkflows,bin} .
mkdir saved
touch saved/A.counts saved/B.counts cell.bam cell.bai ref.fa ref.fai
printf 'CHROM\tPOS\tREF\tALT\n' > empty.tsv
echo '{"samples":["A","B"]}' > stats.json
printf 'donor_id,cell_id,sample_id\ndemo,A,libA\ndemo,B,libB\n' > samples.csv
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tlibA\tlibB\n' > calls.vcf
printf 'chr1\t1\t.\tA\tC\t80\tPASS\tQD=9\tGT:AD:DP:GQ\t0/1:5,5:10:60\t0/1:5,5:10:60\n' >> calls.vcf
sed 's/libA/A/;s/libB/B/' calls.vcf > same.vcf
cat > check.nf <<'EOF'
include { REPLAY_IDENTITIES; REPLAY_IDENTITIES as EXACT } from './modules/consensus/replay_identities'
include { HC_NORMALIZE } from './modules/haplotypecaller/joint'
include { COUNT_SITES } from './subworkflows/recount'
include { helperFiles } from './subworkflows/inputs'
workflow {
    helpers = helperFiles(['replay_identities.py', 'hc_cohort_p21_filter_to_tsv.py', 'sam_var_presence_to_consensus_tsv.py'])
    REPLAY_IDENTITIES('demo', file('calls.vcf'), file('stats.json'), file('saved'), file('samples.csv'), helpers)
    EXACT('demo', file('same.vcf'), file('stats.json'), file('saved'), [], helpers)
    HC_NORMALIZE('demo', file('calls.vcf'), REPLAY_IDENTITIES.out.map { names -> names.readLines() },
        helperFiles(['hc_cohort_p21_filter_to_tsv.py','filter_hc_historical_primary_chroms.py']))
    cells = channel.of(tuple([cell_id:'A'], file('cell.bam'), file('cell.bai')))
    COUNT_SITES(channel.of(tuple('scan2',file('empty.tsv'))), cells, tuple(file('ref.fa'),file('ref.fai')))
}
EOF
nextflow run check.nf -ansi-log false
diff <(printf 'A\nB\n') <(tail -n +2 results/haplotypecaller/demo.hc.normalized.tsv | cut -f5)
test "$(wc -l < results/counts/scan2/A.counts)" -eq 1

# Same filenames must survive both Conbase branches without any site profile.
mkdir -p conbase/bin conbase/data
echo 'trees = {name: {"samples": ["A","B"]} for name in ("tree1","all")}' > conbase/bin/Params.py
cat > conbase/bin/Main.py <<'PY'
from pathlib import Path
for suffix in ('tsv', 'html', 'pdf'):
    Path('../results/single_cell_mutations.'+suffix).write_text('A:DP\tB:DP\n')
PY
cat > aliases.nf <<'EOF'
include { CONBASE_ANALYZE; CONBASE_ANALYZE as HET_ANALYZE } from './modules/conbase/analyze'
workflow {
    stats = tuple('demo', file('stats.json'))
    cfg = tuple('demo', file('conbase'))
    CONBASE_ANALYZE(stats, cfg)
    HET_ANALYZE(stats, cfg)
}
EOF
nextflow run aliases.nf -ansi-log false
for dir in calls het; do
    test -s "results/conbase/$dir/single_cell_mutations.tsv"
done
