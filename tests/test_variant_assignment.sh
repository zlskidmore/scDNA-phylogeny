#!/usr/bin/env bash
# Synthetic replay only. Requires Nextflow, Python, R, ape and data.table.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"

# Reordered bulk columns, one shared variant, one missing observation and
# one non-clade pattern. Only the A+B variant and the C tip should match.
echo '((A,B)96:0.1,C,Ancestral);' > tree.nwk
printf 'B\tC\tA\tCHROM\tPOS\tREF\tALT\n1\t0\t1\tchr1\t1\tA\tG\n' > bulk.tsv
printf 'CHROM\tPOS\tREF\tALT\n' > empty.tsv
cp empty.tsv hc.tsv
mkdir hc empty
for cell in A B C; do
    printf 'CHROM\tPOS\tcov\tA\tC\tG\tT\tN\n' > "empty/$cell.counts"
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

nextflow run "$repo/main.nf" --entry VARIANT_ASSIGNMENT -ansi-log false \
    --donor_id demo --tree tree.nwk --bulk_presence bulk.tsv \
    --hc4k_sites hc.tsv --hc4k_counts hc --conbase_sites empty.tsv --conbase_counts empty \
    --scan2_sites empty.tsv --scan2_counts empty
cd results/sequoia/variant_assignment
grep -q $'\tA,B\t1\t1\t0\t0\t2\t1$' clade_and_tips_counts.all_dedup.tsv
grep -q $'\tC\t0\t1\t0\t0\t1\t1$' clade_and_tips_counts.all_dedup.tsv
test "$(wc -l < merged.uniq.refalt.list)" -eq 3
test "$(wc -l < variants_by_source.tsv)" -eq 4
