#!/bin/bash
# Compile the mapper into mapper/bin/ (works from any directory).
# Two binaries: an AVX2 (x86-64-v3) build and a generic x86-64 build; run.sh
# picks the AVX2 one when the CPU supports it.
set -e
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$DIR/bin"
CXX="${CXX:-g++}"
FLAGS="-O3 -std=c++17 -pthread -DNDEBUG"
$CXX $FLAGS -o "$DIR/bin/mapper_generic.tmp" "$DIR/src/main.cpp"
mv "$DIR/bin/mapper_generic.tmp" "$DIR/bin/mapper_generic"
if echo 'int main(){}' | $CXX -march=x86-64-v3 -x c++ - -o /dev/null 2>/dev/null; then
    $CXX $FLAGS -march=x86-64-v3 -o "$DIR/bin/mapper_avx2.tmp" "$DIR/src/main.cpp"
    mv "$DIR/bin/mapper_avx2.tmp" "$DIR/bin/mapper_avx2"
fi
echo "built in $DIR/bin"
