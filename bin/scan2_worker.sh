#!/bin/bash
set -euo pipefail
run=$1
name=$2
limit=$3
bulk=$4
list=$5
ref=$6
res=$7
shift 7
cd "$run"
export OPENBLAS_NUM_THREADS=1
export HOME="$run/.home" XDG_CACHE_HOME="$run/.cache" XDG_CONFIG_HOME="$run/.config"
mkdir -p "$HOME" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME"

# Locate the image's SCAN2 environment and supply python if only python3 exists.
bin=
for candidate in "$(command -v scan2 || true)" /{miniconda3,opt/conda}/{envs/scan2/bin,bin}/scan2; do
    if [[ -f "$candidate" && -x "$candidate" ]]; then bin="$candidate"; break; fi
done
[[ -n "$bin" ]] || { echo "SCAN2 executable missing" >&2; exit 1; }
export PATH="$(dirname "$bin"):$PATH"
if ! command -v python >/dev/null; then
    command -v python3 >/dev/null
    mkdir -p "$run/.scan2_shim"
    ln -sf "$(command -v python3)" "$run/.scan2_shim/python"
    export PATH="$run/.scan2_shim:$PATH"
fi
python --version
args=()
while IFS= read -r bam; do
    [[ -r "$bam" && -r "$bam.bai" ]] || { echo "Not visible in Docker: $bam" >&2; exit 1; }
    args+=(--sc-bam "$bam")
done < "$list"

# Keep the historical configuration for both GATK backends.
"$bin" -d "$name" init
"$bin" -d "$name" config --verbose --ref "$ref" \
    --dbsnp "$res/common_all_20180418.vcf" --phaser eagle \
    --eagle-refpanel "$res/eagle_1000g_panel" \
    --eagle-genmap "$res/genetic_map_hg38_withX.txt.gz" \
    --genome hg38 --regions-file "$res/all_sequences.6Mbp.bed" \
    --gatk gatk4_joint --bulk-bam "$bulk" "${args[@]}"
"$bin" -d "$name" validate
cd "$name"
mkdir -p out err
if [[ "${SCAN2_GATK_MODE:-native}" == native ]]; then
    exec "$bin" run --joblimit "$limit" "$@"
fi

# Present both VCFs as existing inputs. The native --gatk-vcf option covers MQ60 only.
[[ "$SCAN2_GATK_MODE" == nextflow ]]
mkdir -p gatk rules
for mq in 1 60; do
    for suffix in vcf vcf.idx; do
        file="hc_raw.mmq${mq}.${suffix}"
        test -s "$run/precalled/$file"
        ln -s "$run/precalled/$file" "gatk/$file"
    done
done

# Use a private copy of the pinned rules. Remove only the two GATK producers.
src="$(dirname "$bin")/../lib/scan2"
cp "$src"/Snakefile "$src"/snakefile.* rules/
grep -qx 'include: "snakefile.select_gatk"' rules/snakefile.call_mutations
grep -qx '    include: "snakefile.gatk4_joint"' rules/snakefile.select_gatk
test "$(grep -c '^rule ' rules/snakefile.gatk4_joint)" = 2
grep -qx 'rule gatk_scatter:' rules/snakefile.gatk4_joint
grep -qx 'rule gatk_gather:' rules/snakefile.gatk4_joint
echo '# Raw joint VCFs supplied by Nextflow' > rules/snakefile.gatk4_joint

# Snakemake has no timings for the Nextflow tasks. Keep its downstream metrics.
python - "$src/collect_benchmarks.sh" <<'PYTHON'
from pathlib import Path
import sys
text = Path(sys.argv[1]).read_text()
start = text.index('    echo "GATK (MMQ >= 60)"', text.index('elif [ "x$analysis" == "xcall_mutations"'))
stop = text.index('    echo "Depth profiling"', start)
text = (text[:start] + text[stop:]).replace('head -1 $sd/gatk/gather_benchmark.mmq60.tsv',
                                            'head -1 $sd/depth_profile/benchmark_joint_depth_matrix.txt')
Path('rules/collect_benchmarks.sh').write_text(text)
rules = Path('rules/snakefile.call_mutations')
command = '{config[scripts]}/collect_benchmarks.sh'
if rules.read_text().count(command) != 1:
    raise SystemExit('Unexpected SCAN2 benchmark rule')
rules.write_text(rules.read_text().replace(command, 'bash rules/collect_benchmarks.sh'))
PYTHON
exec "$bin" --snakefile "$PWD/rules/Snakefile" run --joblimit "$limit" "$@"
