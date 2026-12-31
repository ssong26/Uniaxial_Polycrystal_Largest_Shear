#!/bin/sh
# Exact computations that belong to the proofs.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
for k in max_family general_max; do
  python3 checks/$k.py > outputs/$k.txt
  tail -n 1 outputs/$k.txt
done
