#!/usr/bin/env bash
# Full replay: build at -O0 and -O2, audit the instructions, run every segment, compare, check the joins.
# Usage: replay02.sh OUTDIR [JOBS]   (about 40 CPU minutes at -O2, a few times longer at -O0)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); out=${1:?give an output directory}; jobs=${2:-2}
F="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
for o in O0 O2; do
  mkdir -p "$out/$o"
  gcc -$o $F "$here/kds_interval02.c" -o "$out/kds02_$o" -lm
  objdump -d --no-show-raw-insn "$out/kds02_$o" > "$out/kds02_$o.asm"
  n=$(grep -cE '\b(v?f(n)?m(add|sub)[0-9]*[sp]d|v?sqrt[sp]d|f(ld|st|stp|add|mul|div|sqrt|sub)[a-z]*)\b' "$out/kds02_$o.asm" || true)
  echo "$o: FMA, hardware sqrt or x87 arithmetic instructions: $n"
done
n=$(wc -l < "$here/segments.txt")
for o in O2 O0; do
  for i in $(seq 1 "$n"); do
    read -r a b s d < <(sed -n "${i}p" "$here/segments.txt")
    printf '%s\0' "'$out/kds02_$o' -v del=${d:-0.004} x0=$a x1=$b seed=$s > '$out/$o/$(printf %02d "$i").txt'"
  done
done | xargs -0 -P "$jobs" -I{} bash -c '{}'
for i in $(seq 1 "$n"); do i=$(printf %02d "$i"); cmp "$out/O0/$i.txt" "$out/O2/$i.txt"; done
h0=$(cat "$out"/O0/*.txt | sha256sum | cut -d" " -f1); h2=$(cat "$out"/O2/*.txt | sha256sum | cut -d" " -f1)
[ "$h0" = "$h2" ] || { echo "SHA-256 differs between -O0 and -O2"; exit 1; }
echo "-O0 == -O2 for all $n segments, SHA-256 of the concatenated output: $h2"
python3 "$here/link_check.py" "$out/O2"
