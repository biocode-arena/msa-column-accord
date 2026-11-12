#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
"${CXX:-g++}" -O3 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc -DNDEBUG align.cpp -o aligner
