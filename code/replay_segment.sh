#!/usr/bin/env bash
# Rerun one of the 24 segments at -O2 and print its output. Usage: replay_segment.sh NUMBER OUTDIR
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); i=${1:?segment number}; out=${2:?output directory}
mkdir -p "$out"
gcc -O2 -std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin "$here/kds_interval02.c" -o "$out/kds02_O2" -lm
read -r a b s d < <(sed -n "${i}p" "$here/segments.txt")
"$out/kds02_O2" -v del="${d:-0.004}" x0="$a" x1="$b" seed="$s"
