#!/usr/bin/env bash
set -euo pipefail
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [[ $# -ne 3 ]]; then
    echo 'usage: run.sh <in.fasta> <out.afa> <threads>' >&2
    exit 2
fi
export OMP_NUM_THREADS="$3"
export OMP_DYNAMIC=FALSE
exec "$base/aligner" "$1" "$2" "$3"
