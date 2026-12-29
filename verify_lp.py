"""Standalone verifier for binary Legendre pairs in ASCII +/- format.

Uses only the Python standard library (Python 3.10+).
For each file containing two lines A and B of equal odd length L:
- verifies the +/- alphabet and equal odd length L,
- verifies |sum(A)| == 1 and |sum(B)| == 1,
- verifies PAF_A(s) + PAF_B(s) == -2 for every shift 1 <= s < L,
- constructs the (2L + 2) x (2L + 2) bordered two-circulant Hadamard matrix H
  and verifies both H H^T = (2L + 2) I and H^T H = (2L + 2) I across all pairs.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
from pathlib import Path
import time

ROOT = Path(__file__).resolve().parent


def parse_seq(line: bytes, path: Path, idx: int) -> list[int]:
    seq: list[int] = []
    for ch in line:
        if ch == 43:
            seq.append(1)
        elif ch == 45:
            seq.append(-1)
        else:
            raise ValueError(f"{path}: invalid character {ch!r} in line {idx}")
    return seq


def check_hadamard(rows: list[list[int]], n: int) -> None:
    half = n // 2
    row_bits = [sum((1 << c) for c, v in enumerate(row) if v == -1) for row in rows]
    for i in range(n):
        ai = row_bits[i]
        for j in range(i):
            d = (ai ^ row_bits[j]).bit_count()
            if d != half:
                raise ValueError(f"Rows {i} and {j} have dot product {n - 2 * d}")

    col_bits = [sum((1 << r) for r in range(n) if rows[r][c] == -1) for c in range(n)]
    for i in range(n):
        ai = col_bits[i]
        for j in range(i):
            d = (ai ^ col_bits[j]).bit_count()
            if d != half:
                raise ValueError(f"Columns {i} and {j} have dot product {n - 2 * d}")


def build_bordered_hadamard(a: list[int], b: list[int]) -> list[list[int]]:
    length = len(a)
    n = 2 * length + 2
    s_a = 1 if sum(a) == 1 else -1
    s_b = 1 if sum(b) == 1 else -1
    a_n = [x * s_a for x in a]
    b_n = [x * s_b for x in b]

    rows: list[list[int]] = []
    rows.append([-1, -1] + [1] * length + [1] * length)
    rows.append([-1, 1] + [1] * length + [-1] * length)
    for i in range(length):
        row = [1, 1]
        row.extend(a_n[(j - i) % length] for j in range(length))
        row.extend(b_n[(j - i) % length] for j in range(length))
        rows.append(row)
    for i in range(length):
        row = [1, -1]
        row.extend(b_n[(i - j) % length] for j in range(length))
        row.extend(-a_n[(i - j) % length] for j in range(length))
        rows.append(row)
    assert len(rows) == n
    return rows


def verify_file(path: Path) -> None:
    t0 = time.monotonic()
    raw = path.read_bytes()
    digest = sha256(raw).hexdigest()
    lines = raw.splitlines()
    if len(lines) != 2:
        raise ValueError(f"{path}: expected 2 lines, got {len(lines)}")

    a = parse_seq(lines[0], path, 0)
    b = parse_seq(lines[1], path, 1)
    if len(a) != len(b):
        raise ValueError(f"{path}: unequal sequence lengths {len(a)} and {len(b)}")
    length = len(a)
    if length < 3 or length % 2 == 0:
        raise ValueError(f"{path}: length {length} is not an odd integer >= 3")

    sum_a, sum_b = sum(a), sum(b)
    if abs(sum_a) != 1 or abs(sum_b) != 1:
        raise ValueError(f"{path}: expected |sum| == 1, got sumA={sum_a}, sumB={sum_b}")

    for s in range(1, length):
        paf = sum(a[i] * a[(i + s) % length] + b[i] * b[(i + s) % length] for i in range(length))
        if paf != -2:
            raise ValueError(f"{path}: PAF sum at lag {s} is {paf}, expected -2")

    n = 2 * length + 2
    h = build_bordered_hadamard(a, b)
    check_hadamard(h, n)
    pairs = n * (n - 1) // 2
    elapsed = time.monotonic() - t0
    print(
        f"PASS {path}: L={length}, sums=({sum_a}, {sum_b}), "
        f"all {length - 1} PAF lags=-2, H_{n} {pairs:,} row & column pairs orthogonal [{elapsed:.2f}s]"
    )
    print(f"     SHA-256: {digest}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("files", nargs="*", type=Path, help="Legendre pair files (*AB.txt)")
    ap.add_argument("--all", action="store_true", help="Verify all legendre-pairs/*/*AB.txt")
    args = ap.parse_args()

    targets: list[Path] = list(args.files)
    if args.all or not targets:
        targets.extend(sorted(ROOT.glob("legendre-pairs/*/*AB.txt")))
    if not targets:
        ap.error("No Legendre pair files found.")

    for target in targets:
        verify_file(target)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
