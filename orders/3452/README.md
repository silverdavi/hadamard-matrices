# Order 3452

Explicit real Hadamard matrix $H \in \{-1, 1\}^{3452 \times 3452}$ with $H H^{\mathsf{T}} = H^{\mathsf{T}} H = 3452 I_{3452}$.

- **Factorization:** $3452 = 4 \cdot 863$
- **Status:** Smallest open order up to 10,000 in Table 5 of Egan, Kotsireas, London, and Ó Catháin (`arXiv:2610.27175v3`, 13 December 2026).
- **File:** `H3452.txt.gz` (3,452 lines of 3,452 ASCII `+`/`-` signs with LF endings when decompressed)
- **SHA-256 (uncompressed `H3452.txt`):** `45d381ae315ef710c76819a8b53c83008f6bc9cd8b04371a08017710606424bd`
- **Full construction, proof, and paper:** https://github.com/silverdavi/hadamard-3452 and https://doi.org/10.5281/zenodo.25674784 and Lean 4 formalization at https://github.com/silverdavi/hadamard-3452-palomar.

## Verify

```bash
python3 ../../verify.py --both H3452.txt.gz
```

This is an existence result for order 3452 and makes no claim about matrix inequivalence.
