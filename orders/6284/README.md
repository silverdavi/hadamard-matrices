# Order 6284

Explicit real Hadamard matrix $H \in \{-1, 1\}^{6284 \times 6284}$ with $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 6284 I_{6284}$.

- **Factorization:** $6284 = 4 \cdot 1571$
- **Status:** Listed as open in Table 5 of Egan, Kotsireas, London, and Ó Catháin (`arXiv:2610.27175v3`, 13 December 2026) and on Math74 (`https://math74.com/Hadamard/unknown`, checked 29 December 2026).
- **Form:** Normalized (row 0 and column 0 are all `+1`).
- **File:** `H6284.txt.gz` (6,284 lines of 6,284 ASCII `+`/`-` signs with LF endings when decompressed)
- **SHA-256 (uncompressed `H6284.txt`):** `cdbf376e34f63840fac25f48d66505427639c8ebc68d423b9689567732296a94`

## Verify

```bash
python3 ../../verify.py --both H6284.txt.gz
```

Every one of the 19,741,186 distinct row pairs (and 19,741,186 column pairs) differs in exactly 3,142 positions. This is an existence result for order 6284 and makes no claim about matrix inequivalence or priority over unpublished work.
