"""Standalone verifier for real Hadamard matrices in ASCII +/- format.

Uses only the Python standard library (Python 3.10+). Supports .txt and .txt.gz.
Checks dimensions, alphabet, exact uncompressed SHA-256, all N(N-1)/2 distinct
row pairs (H H^T = N I), and optionally all N(N-1)/2 distinct column pairs
(H^T H = N I).
"""
from __future__ import annotations

import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent
BITS = bytes.maketrans(b"+-", b"01")


def read_matrix(path: Path) -> tuple[list[bytes], str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as f:
        raw = f.read()
    digest = sha256(raw).hexdigest()
    lines = raw.splitlines()
    return lines, digest


def check_pairs(vectors: list[int], n: int, label: str) -> int:
    half = n // 2
    pairs = 0
    for i, a in enumerate(vectors):
        for j in range(i):
            d = (a ^ vectors[j]).bit_count()
            if d != half:
                raise ValueError(f"{label} {i} and {j} have dot product {n - 2 * d}")
        pairs += i
    return pairs


def verify_file(path: Path, check_cols: bool = False) -> None:
    t0 = time.monotonic()
    lines, digest = read_matrix(path)
    if not lines:
        raise ValueError(f"{path}: empty file")
    n = len(lines)
    if n % 4 != 0:
        raise ValueError(f"{path}: order {n} is not divisible by 4")

    rows: list[int] = []
    plus_count = 0
    for i, line in enumerate(lines):
        if len(line) != n:
            raise ValueError(f"{path}: row {i} has length {len(line)}, expected {n}")
        pc = line.count(43)
        mc = line.count(45)
        if pc + mc != n:
            raise ValueError(f"{path}: invalid character in row {i}")
        plus_count += pc
        rows.append(int(line.translate(BITS), 2))

    row_pairs = check_pairs(rows, n, "Rows")
    msg = (
        f"PASS {path.name}: order {n}, {n * n:,} signs "
        f"(+{plus_count:,} / -{n * n - plus_count:,}), "
        f"{row_pairs:,} row pairs orthogonal (H H^T = {n} I)"
    )

    if check_cols:
        cols = [0] * n
        for r_idx, line in enumerate(lines):
            bit = 1 << r_idx
            for c_idx, ch in enumerate(line):
                if ch == 45:
                    cols[c_idx] |= bit
        col_pairs = check_pairs(cols, n, "Columns")
        msg += f", {col_pairs:,} column pairs orthogonal (H^T H = {n} I)"

    elapsed = time.monotonic() - t0
    print(f"{msg} [{elapsed:.2f}s]")
    print(f"     SHA-256 (uncompressed): {digest}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("files", nargs="*", type=Path, help="Matrix files (.txt or .txt.gz)")
    ap.add_argument("--all", action="store_true", help="Verify all orders/*/H*.txt.gz")
    ap.add_argument("--both", action="store_true", help="Also verify all column pairs (H^T H = N I)")
    args = ap.parse_args()

    targets: list[Path] = list(args.files)
    if args.all or not targets:
        targets.extend(sorted(ROOT.glob("orders/*/H*.txt.gz")))
    if not targets:
        ap.error("No matrix files found.")

    for target in targets:
        verify_file(target, check_cols=args.both)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
