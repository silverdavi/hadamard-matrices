# Legendre pair of length 195

Verified binary Legendre pair $(A, B) \in \{-1, 1\}^{195} \times \{-1, 1\}^{195}$ satisfying $\sum A = \sum B = 1$ and $\operatorname{PAF}_A(s) + \operatorname{PAF}_B(s) = -2$ for all $1 \le s \le 194$, yielding a bordered two-circulant Hadamard matrix of order $2 \cdot 195 + 2 = 392$.

- **Factorization:** $195 = 3 \cdot 5 \cdot 13$ (Hadamard order $392 = 8 \cdot 49$)
- **Symmetry:** Invariant under $H = \langle (-1, 1, 1), (1, -1, 1), (1, 1, 3) \rangle \cong C_2^2 \times C_3$ (order 12, 30 orbits).
- **File:** `AB.txt` (two lines of 195 ASCII `+`/`-` characters)
- **SHA-256:** `ba66f2b3b275c0c0a416dffbdcf013e892876cd1b605c4f310e618234b8b7a2f`

## Verify

```bash
python3 ../../verify_lp.py AB.txt
```
