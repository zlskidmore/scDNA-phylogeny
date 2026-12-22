#!/usr/bin/env bash
# Test orchestration with synthetic inputs and stand-ins for external callers.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
d=$PWD
cp -R "$repo"/{main.nf,nextflow.config,conf,modules,subworkflows,bin,assets} .
touch normal.bam normal.bam.bai tumor.bam tumor.bam.bai ref.fa ref.fa.fai ref.dict db.vcf.gz db.vcf.gz.tbi
mkdir -p saved mocks
printf 'donor_id,cell_id,cell_type,bam,sample_id\ndemo,A,HSC,%s/normal.bam,libA\ndemo,B,MPP,%s/tumor.bam,libB\n' "$d" "$d" > samples.csv
for id in A B; do
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tlib%s\n' "$id" | gzip > "saved/$id.hc.g.vcf.gz"
  echo stub > "saved/$id.hc.g.vcf.gz.tbi"
  mkdir -p "saved/lib$id"
  echo stub > "saved/lib$id/scan2_object.rda"
done
cat > mocks/java <<'EOF'
#!/bin/bash
set -eu
while [[ "$1" != "-O" ]]; do shift; done
touch "$2" "$2.tbi"
EOF
cat > mocks/bedtools <<'EOF'
#!/bin/bash
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tlibB\tlibA\nchr1\t10\t.\tA\tC\t50\tPASS\tQD=10\tGT:AD:DP:GQ\t0/1:3,4:7:40\t0/1:5,5:10:60\n'
EOF
printf '#!/bin/bash\ngzip "$@"\n' > mocks/bgzip
printf '#!/bin/bash\ntouch "$3.tbi"\n' > mocks/tabix
cat > mocks/scan2 <<'EOF'
import pathlib,sys
if sys.argv[-1]=='rescue':
 p=pathlib.Path('rescue')
 p.mkdir()
 (p/'rescued_muts.txt').write_text('chr\tpos\trefnt\taltnt\tmuttype\tpass\trescue\nchr1\t10\tA\tC\tsnv\tTRUE\tFALSE\n')
EOF
printf '#!/bin/bash\nexec python3 "$@"\n' > mocks/python
chmod +x mocks/*
echo "process.beforeScript = 'export PATH=$PWD/mocks:\$PATH'" > mock.config
nextflow -c mock.config run main.nf --entry HAPLOTYPECALLER --donor_id demo --samplesheet samples.csv --gvcf_dir saved --fasta "$d/ref.fa" --normal_vcf "$d/db.vcf.gz" -ansi-log false
calls=results/haplotypecaller/demo.hc.normalized.tsv
diff <(printf 'B\nA\n') <(tail -n +2 "$calls" | cut -f5)
echo libB > names; echo libA >> names
nextflow -c mock.config run main.nf --entry SCAN2 --donor_id demo --scan2_objects saved --cell_names names -ansi-log false
test "$(wc -l < results/scan2/scan2.no_indels.refalt.list)" -eq 2

mkdir relocated
cp -R main.nf nextflow.config conf modules subworkflows bin assets relocated/
nextflow -c mock.config run relocated/main.nf --entry SCAN2 --donor_id demo --scan2_objects saved --cell_names names -ansi-log false -resume > resume.log 2>&1
grep -q 'Cached process > .*SCAN2_RESCUE' resume.log
grep -q 'Cached process > .*SCAN2_SITES' resume.log
: > saved/libA/scan2_object.rda
if nextflow -c mock.config run main.nf --entry SCAN2 --donor_id demo --scan2_objects saved --cell_names names -ansi-log false > invalid.log 2>&1; then exit 1; fi
grep -q 'Empty SCAN2 object' invalid.log
