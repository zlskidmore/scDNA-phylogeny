#!/usr/bin/env bash
# Offline fixture. Requires Nextflow and bcftools on PATH.
set -euo pipefail
project=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cat > test.vcf <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FILTER=<ID=Low,Description="Low quality">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	2	.	A	C	.	PASS	.
chr1	2	.	A	C	.	PASS	.
chr1	3	.	C	A	.	.	.
chr1	4	.	T	C	.	Low	.
chr1	5	.	T	TC	.	PASS	.
chr1	6	.	T	C,G	.	PASS	.
chr1	7	.	N	C	.	PASS	.
chr1	10	.	A	G	.	PASS	.
EOF
gzip -c test.vcf > test.vcf.gz

run_bulk() {
    nextflow run "$project/main.nf" --entry BULK_EXCLUSION --donor_id demo --outdir result --bulk_vcf "$1"
}
run_bulk test.vcf.gz
diff <(printf 'CHROM\tPOS\tREF\tALT\nchr1\t10\tA\tG\nchr1\t2\tA\tC\n') result/sequoia/demo.bulk_sites.tsv
sed 's/PASS/./g' test.vcf > raw.vcf
if run_bulk raw.vcf > raw.log 2>&1; then exit 1; fi
grep -q 'No PASS biallelic SNVs' raw.log
