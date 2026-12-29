# Order 3628

Explicit real Hadamard matrix $H \in \{-1, 1\}^{3628 \times 3628}$ with $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 3628 I_{3628}$.

- **Factorization:** $3628 = 4 \cdot 907$
- **Status:** Listed as open in Table 5 of Egan, Kotsireas, London, and Ó Catháin (`arXiv:2610.27175v3`, 13 December 2026) and on Math74 (`https://math74.com/Hadamard/unknown`, checked 29 December 2026).
- **Form:** Normalized (row 0 and column 0 are all `+1`).
- **File:** `H3628.txt.gz` (3,628 lines of 3,628 ASCII `+`/`-` signs with LF endings when decompressed)
- **SHA-256 (uncompressed `H3628.txt`):** `2200285f17af8a1d7a777df83b1368279ac93535bb220b40e65bbbcd0e32a096`

## Verify

```bash
python3 ../../verify.py --both H3628.txt.gz
```

Every one of the 6,579,378 distinct row pairs (and 6,579,378 column pairs) differs in exactly 1,814 positions. This is an existence result for order 3628 and makes no claim about matrix inequivalence or priority over unpublished work.
