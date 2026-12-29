#!/bin/sh
set -eu

echo "==> 1. Verifying SHA256SUMS"
shasum -a 256 -c SHA256SUMS

echo "==> 2. Checking all matrices with verify.py (rows and columns)"
python3 verify.py --all --both

echo "==> 3. Compiling verify_dense.cpp and verifying exact integer Gram matrices"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT
c++ -O3 -std=c++17 verify_dense.cpp -o "$TMPDIR_WORK/verify_dense"

for gz in orders/*/H*.txt.gz; do
  base="$(basename "$gz" .gz)"
  echo "--- $gz ---"
  gzip -dc "$gz" > "$TMPDIR_WORK/$base"
  "$TMPDIR_WORK/verify_dense" "$TMPDIR_WORK/$base"
  rm -f "$TMPDIR_WORK/$base"
done

echo "==> 4. Verifying binary Legendre pairs with verify_lp.py"
python3 verify_lp.py --all

echo "ALL CHECKS PASSED."
