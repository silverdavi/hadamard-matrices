# Order 3788

Explicit real Hadamard matrix $H \in \{-1, 1\}^{3788 \times 3788}$ with $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 3788 I_{3788}$.

- **Factorization:** $3788 = 4 \cdot 947$
- **Status:** Listed as open in Table 5 of Egan, Kotsireas, London, and Ó Catháin (`arXiv:2610.27175v3`, 13 December 2026) and on Math74 (`https://math74.com/Hadamard/unknown`, checked 29 December 2026).
- **Form:** Normalized (row 0 and column 0 are all `+1`).
- **File:** `H3788.txt.gz` (3,788 lines of 3,788 ASCII `+`/`-` signs with LF endings when decompressed)
- **SHA-256 (uncompressed `H3788.txt`):** `56919c8f1b527d235d3cde0659bd5ad61b618a5bf65be6ddc4f1cc4d2027a593`

## Verify

```bash
python3 ../../verify.py --both H3788.txt.gz
```

Every one of the 7,172,578 distinct row pairs (and 7,172,578 column pairs) differs in exactly 1,894 positions. This is an existence result for order 3788 and makes no claim about matrix inequivalence or priority over unpublished work.
