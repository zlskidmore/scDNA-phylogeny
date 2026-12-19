#!/bin/bash
set -euo pipefail
run=$1
name=$2
limit=$3
bulk=$4
list=$5
ref=$6
res=$7
mounts=$8
image=$9
cd "$run"
unset LSF_DOCKER_PORTS
export LSF_DOCKER_NETWORK=host LSF_DOCKER_IPC=host LSF_DOCKER_VOLUMES="$mounts"
export OPENBLAS_NUM_THREADS=1
export HOME="$run/.home" XDG_CACHE_HOME="$run/.cache" XDG_CONFIG_HOME="$run/.config"
mkdir -p "$HOME" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME"
command -v bsub >/dev/null || { echo "Nested bsub unavailable in master" >&2; exit 1; }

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

# Match the historical Eagle phasing, 6 Mb intervals and internal joint calling.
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
cluster="bsub -q general -G compute-oncology -n {threads} -M {resources.mem_mb} -R 'select[mem>{resources.mem_mb}] rusage[mem={resources.mem_mb}] span[hosts=1]' -oo out/%J.out -eo err/%J.err -a 'docker($image)'"
"$bin" run --joblimit "$limit" --cluster "$cluster"
