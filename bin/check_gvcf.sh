#!/usr/bin/env bash
set -eu
# The header reader exits early, so gzip may receive SIGPIPE.
set +o pipefail
sample=$(gzip -dc "$1" | awk -F '\t' '$1=="#CHROM" {if(NF==10) print $10; exit}')
[[ "$sample" == "$2" ]] || { echo "Expected one GVCF sample $2, found [$sample]" >&2; exit 1; }
