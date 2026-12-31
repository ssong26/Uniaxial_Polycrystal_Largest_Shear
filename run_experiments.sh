#!/bin/sh
# Floating-point experiments, not part of the proofs.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
for k in check_float large_p; do
  python3 -W ignore experiments/$k.py > outputs/$k.txt
done
