#!/bin/bash
# Run in a working directory with a fresh results directory supplied as $1.
set -eu
mkdir -p "$1"
out=$(cd "$1" && pwd)
src=$(cd "$(dirname "$0")" && pwd)
g++ -O3 -std=c++17 "$src/line.cpp" -o "$out/line"
cd "$out"
for i in $(seq 1 12); do
  for spec in "96 45 8" "64 90 6" "48 135 5" "32 240 4" "24 360 3" "16 480 3" "8 600 2"; do
    echo "$spec $i"
  done
done | xargs -P "${JOBS:-7}" -n 4 bash -c '
  seed=$((7113000+100*$1+$4))
  ./line "$1" "$seed" 16 "$2" "$3" > "L$1-$seed.csv"
' run
python "$src/line.py" .
