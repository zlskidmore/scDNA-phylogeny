#!/usr/bin/env bash
# Synthetic Nextflow smoke test. Mock GATK records the ordered intervals per cell.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
mkdir mocks
touch ref.fa ref.fa.fai
echo 'donor_id,cell_id,cell_type,bam,sample_id' > cells.csv
for id in A B; do
    touch "$id.bam" "$id.bam.bai"
    echo "demo,$id,HSC,$PWD/$id.bam,lib$id" >> cells.csv
done
for name in chr2 alt1 alt2 chr1 chrM; do
    printf '@SQ\tSN:%s\tLN:100\n' "$name" >> ref.dict
    printf '%s\t0\t100\n' "$name" >> expected
done
cat > mocks/java <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
inputs=()
while (( $# )); do
    case "$1" in
        HaplotypeCaller|GatherVcfs|IndexFeatureFile) tool=$1 ;;
        -I) inputs+=("$2"); shift ;;
        -O) out=$2; shift ;;
        -L) bed=$2; shift ;;
    esac
    shift
done
case "$tool" in
    HaplotypeCaller)
        { printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tlib%s\n' "${inputs[0]%.bam}"
          if [[ -n ${bed:-} ]]; then cat "$bed"; else echo whole; fi
        } | gzip > "$out" ;;
    GatherVcfs)
        [[ ${#inputs[@]} == 4 ]]
        gzip -dc "${inputs[@]}" | awk 'NR==1 || !/^#/' | gzip > "$out" ;;
    IndexFeatureFile) echo index > "${inputs[0]}.tbi" ;;
esac
MOCK
chmod +x mocks/java
echo "process.beforeScript = 'export PATH=$PWD/mocks:\$PATH'" > mock.config
run_hc() {
    nextflow -c mock.config run "$repo/main.nf" --entry HAPLOTYPECALLER -ansi-log false \
        --donor_id demo --samplesheet "$PWD/cells.csv" --fasta "$PWD/ref.fa" "$@"
}
run_hc
run_hc --sc_hc_mode whole --outdir whole
for id in A B; do
    file=haplotypecaller/gvcf/$id.hc.g.vcf.gz
    test -s "results/$file.tbi"
    diff expected <(gzip -dc "results/$file" | tail -n +2)
    test "$(gzip -dc "whole/$file" | tail -1)" = whole
done
test "$(find results -type f | wc -l)" -eq 4
