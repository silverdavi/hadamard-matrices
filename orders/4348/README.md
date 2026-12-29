# Order 4348

Explicit real Hadamard matrix $H \in \{-1, 1\}^{4348 \times 4348}$ with $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 4348 I_{4348}$.

- **Factorization:** $4348 = 4 \cdot 1087$
- **Status:** Listed as open in Table 5 of Egan, Kotsireas, London, and Ó Catháin (`arXiv:2610.27175v3`, 13 December 2026) and on Math74 (`https://math74.com/Hadamard/unknown`, checked 29 December 2026).
- **Form:** Normalized (row 0 and column 0 are all `+1`).
- **File:** `H4348.txt.gz` (4,348 lines of 4,348 ASCII `+`/`-` signs with LF endings when decompressed)
- **SHA-256 (uncompressed `H4348.txt`):** `0f9b645f121e0e18f9becad55c4d3c68439b5d5cee08637025f10cf90e0f4739`

## Verify

```bash
python3 ../../verify.py --both H4348.txt.gz
```

Every one of the 9,450,378 distinct row pairs (and 9,450,378 column pairs) differs in exactly 2,174 positions. This is an existence result for order 4348 and makes no claim about matrix inequivalence or priority over unpublished work.
