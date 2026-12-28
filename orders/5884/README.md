# Order 5884

Explicit real Hadamard matrix $H \in \{-1, 1\}^{5884 \times 5884}$ with $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 5884 I_{5884}$.

- **Factorization:** $5884 = 4 \cdot 1471$
- **Status:** Listed as open in Table 5 of Egan, Kotsireas, London, and Ó Catháin (`arXiv:2610.27175v3`, 13 December 2026) and on Math74 (`https://math74.com/Hadamard/unknown`, checked 28 December 2026).
- **Form:** Normalized (row 0 and column 0 are all `+1`).
- **File:** `H5884.txt.gz` (5,884 lines of 5,884 ASCII `+`/`-` signs with LF endings when decompressed)
- **SHA-256 (uncompressed `H5884.txt`):** `1b30357152e362b25174298f214dae68ab2bbf26b8814ea3d252f614eb8c7463`
- **Construction note:** Forthcoming.

## Verify

```bash
python3 ../../verify.py --both H5884.txt.gz
```

Every one of the 17,307,786 distinct row pairs (and 17,307,786 column pairs) differs in exactly 2,942 positions. This is an existence result for order 5884 and makes no claim about matrix inequivalence or priority over unpublished work.
