#!/usr/bin/env bash
# Synthetic replay only. Requires Nextflow, Python, R, ape and data.table.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"

# Substitute only the external read counter in a temporary workflow copy.
cp -R "$repo"/{main.nf,nextflow.config,conf,modules,subworkflows,bin} .
sed -i.bak 's|/bin/bam-readcount|mock-readcount|' modules/consensus/recount.nf
cat > bin/mock-readcount <<'EOF'
#!/bin/bash
alt=1
if [[ ${!#} == C.bam ]]; then alt=0; fi
printf 'chr1\t1\tA\t1\tN\tG:%s\n' "$alt"
EOF
chmod +x bin/mock-readcount
touch ref.fa ref.fa.fai
echo 'donor_id,cell_id,cell_type,bam' > cells.csv
printf 'CHROM\tPOS\tREF\tALT\nchr1\t1\tA\tG\n' > bulk.tsv

# Only the shared A+B variant and the C tip should match.
echo '((A,B)96:0.1,C,Ancestral);' > tree.nwk
printf 'CHROM\tPOS\tREF\tALT\n' > empty.tsv
cp empty.tsv hc.tsv
mkdir hc empty
for cell in A B C; do
    printf 'CHROM\tPOS\tcov\tA\tC\tG\tT\tN\n' > "empty/$cell.counts"
    touch "$cell.bam" "$cell.bam.bai"
    echo "demo,$cell,HSC,$PWD/$cell.bam" >> cells.csv
    cp "empty/$cell.counts" "hc/$cell.counts"
done
for pattern in 110 001 101 1-0; do
    pos=$(wc -l < hc.tsv | tr -d ' ')
    printf 'chr1\t%s\tA\tG\n' "$pos" >> hc.tsv
    for cell in A B C; do
        call=${pattern:0:1}
        pattern=${pattern:1}
        if [[ $call == - ]]; then continue; fi
        printf 'chr1\t%s\t1\t%s\t0\t%s\t0\t0\n' "$pos" "$((1-call))" "$call" >> "hc/$cell.counts"
    done
done

nextflow run main.nf --entry VARIANT_ASSIGNMENT -ansi-log false \
    --donor_id demo --tree tree.nwk --samplesheet cells.csv --fasta ref.fa --bulk_sites bulk.tsv \
    --hc4k_sites hc.tsv --hc4k_counts hc --conbase_sites empty.tsv --conbase_counts empty \
    --scan2_sites empty.tsv --scan2_counts empty
cd results/sequoia/variant_assignment
grep -q $'\tA,B\t1\t1\t0\t0\t2\t1$' clade_and_tips_counts.all_dedup.tsv
grep -q $'\tC\t0\t1\t0\t0\t1\t1$' clade_and_tips_counts.all_dedup.tsv
test "$(wc -l < merged.uniq.refalt.list)" -eq 3
test "$(wc -l < variants_by_source.tsv)" -eq 4

# The shared site is excluded by default and included only once with bulk.
cd "$tmp"
matrices() {
    nextflow run main.nf --entry MATRICES -ansi-log false --donor_id demo \
        --hc4k_sites hc.tsv --hc4k_counts hc --conbase_sites empty.tsv --conbase_counts empty \
        --scan2_sites empty.tsv --scan2_counts empty "$@"
}
matrices --bulk_nr bulk.tsv --bulk_nv bulk.tsv --outdir excluded
matrices --exclude_bulk false --bulk_sites bulk.tsv --bulk_counts results/counts/bulk --outdir included
for suffix in totaldepth variantdepth; do
    excluded="excluded/sequoia/input/3callersnobulk_${suffix}.tsv"
    included="included/sequoia/input/allcallers_${suffix}.tsv"
    test "$(grep -c '^1_1_A_G' "$included")" -eq 1
    grep -v '^1_1_A_G' "$included" | diff "$excluded" -
done
