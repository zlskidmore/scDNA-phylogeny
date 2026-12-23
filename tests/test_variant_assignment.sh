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
printf 'CHROM\tPOS\tREF\tALT\nchr1\t1\tA\tG\nchr1\t5\tA\tG\nchrM\t6\tA\tG\n' > bulk.tsv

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

# Alternate contigs are eligible for assignment but never for tree building.
printf 'chr1_KI270707v1_random\t7\tA\tG\n' >> hc.tsv
for cell in A B C; do
    printf 'chr1_KI270707v1_random\t7\t1\t0\t0\t1\t0\t0\n' >> "hc/$cell.counts"
done

nextflow run main.nf --entry VARIANT_ASSIGNMENT -ansi-log false \
    --donor_id demo --tree tree.nwk --samplesheet cells.csv --fasta ref.fa --bulk_sites bulk.tsv \
    --hc4k_sites hc.tsv --hc4k_counts hc --conbase_sites empty.tsv --conbase_counts empty \
    --scan2_sites empty.tsv --scan2_counts empty
cd results/sequoia/variant_assignment
grep -q $'\tA,B\t1\t1\t0\t0\t2\t1$' clade_and_tips_counts.all_dedup.tsv
grep -q $'\tC\t0\t1\t0\t0\t1\t1$' clade_and_tips_counts.all_dedup.tsv
test "$(wc -l < merged.uniq.refalt.list)" -eq 4
test "$(wc -l < variants_by_source.tsv)" -eq 5
grep -q "^chr1_KI270707v1_random" variants_by_source.tsv

# Position 1 is shared, position 5 is bulk-only and positions 2-4 are single-cell only.
cd "$tmp"
matrices() {
    nextflow run main.nf --entry MATRICES -ansi-log false --donor_id demo \
        --hc4k_sites hc.tsv --hc4k_counts hc --conbase_sites empty.tsv --conbase_counts empty \
        --scan2_sites empty.tsv --scan2_counts empty "$@"
}
matrices --bulk_sites bulk.tsv --bulk_counts results/counts/bulk --outdir included
matrices --phylogeny_mode singlecell --outdir cells
matrices --phylogeny_mode exclude_bulk --bulk_nr bulk.tsv --bulk_nv bulk.tsv --outdir excluded
for suffix in totaldepth variantdepth; do
    excluded="excluded/sequoia/input/exclude_bulk_${suffix}.tsv"
    single="cells/sequoia/input/singlecell_${suffix}.tsv"
    included="included/sequoia/input/allcallers_${suffix}.tsv"
    test "$(grep -c '^1_1_A_G' "$included")" -eq 1
    test "$(grep -c '^1_5_A_G' "$included")" -eq 1
    test "$(wc -l < "$included")" -eq 6
    grep -v '^1_5_A_G' "$included" | diff "$single" -
    grep -v '^1_1_A_G' "$single" | diff "$excluded" -
done
