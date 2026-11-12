#!/bin/bash
# Usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
set -e
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -x "$DIR/bin/mapper_generic" ]; then
    bash "$DIR/build.sh" >&2
fi
BIN="$DIR/bin/mapper_generic"
if [ -x "$DIR/bin/mapper_avx2" ] && grep -q -w avx2 /proc/cpuinfo 2>/dev/null && grep -q -w bmi2 /proc/cpuinfo 2>/dev/null; then
    BIN="$DIR/bin/mapper_avx2"
fi
THREADS="${4:-8}"
MAPPER_PYTHON="$(command -v python3 || command -v python || echo python3)"
export MAPPER_PYTHON
exec "$BIN" "$1" "$2" "$3" "$THREADS" "$DIR/gunzip.py"
