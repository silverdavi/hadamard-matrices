# Order 9692

Explicit real Hadamard matrix $H \in \{-1, 1\}^{9692 \times 9692}$ with $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 9692 I_{9692}$.

- **Factorization:** $9692 = 4 \cdot 2423$
- **Status:** Listed as open in Table 5 of Egan, Kotsireas, London, and Ó Catháin (`arXiv:2610.27175v3`, 13 December 2026) and on Math74 (`https://math74.com/Hadamard/unknown`, checked 1 January 2027).
- **Form:** Normalized (row 0 and column 0 are all `+1`).
- **File:** `H9692.txt.gz` (9,692 lines of 9,692 ASCII `+`/`-` signs with LF endings when decompressed)
- **SHA-256 (uncompressed `H9692.txt`):** `f10f467327c09101ee4a7f8c9a3a440da15c83f4203b19bb42d164bed81dd685`

## Verify

```bash
python3 ../../verify.py --both H9692.txt.gz
```

Every one of the 46,962,586 distinct row pairs (and 46,962,586 column pairs) differs in exactly 4,846 positions. This is an existence result for order 9692 and makes no claim about matrix inequivalence or priority over unpublished work.
