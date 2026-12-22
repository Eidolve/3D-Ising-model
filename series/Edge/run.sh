#!/bin/sh
set -eu
g++ -O3 -std=c++17 edge.cpp -o edge
set -- 25000 50000 75000 100000 125000 150000 175000 180000 190000 195000 200000 205000 207500 209000 210000 210500 211000 211025 211030
for m in 2 8 12 14; do
  ./edge "$m" "$@"
done > sectors.csv
python support.py
python inverse.py
python response.py
