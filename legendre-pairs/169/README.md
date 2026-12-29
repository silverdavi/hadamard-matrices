# Legendre pairs of length 169

Two inequivalent canonical binary Legendre pairs $(A, B) \in \{-1, 1\}^{169} \times \{-1, 1\}^{169}$ satisfying $\sum A = \sum B = 1$ and $\operatorname{PAF}_A(s) + \operatorname{PAF}_B(s) = -2$ for all $1 \le s \le 168$, yielding bordered two-circulant Hadamard matrices of order $2 \cdot 169 + 2 = 340$.

- **Factorization:** $169 = 13^2$ (Hadamard order $340 = 4 \cdot 5 \cdot 17$)
- **Symmetry:** Under $H_3 = \langle 146 \rangle \le (\mathbb{Z}/169\mathbb{Z})^*$ with swap multiplier $B_x = A_{99x}$ ($A_0 = +1$), an exhaustive search over all 18 canonical $\operatorname{Swap}(\mu = 8)$ 13-compression profiles found exactly these two solutions (remaining 16 profiles UNSAT).
- **Inequivalence:** Distinct 13-compression peak magnitudes (`5` for Profile 5, `7` for Profile 16).

| File | Profile | `k` | `SHA-256` |
|---|---|---|---:|
| `profile05_AB.txt` | Profile 5 | `(4, 8, 8, 7)` | `24402eef43e5eb02c7dd58c3c309ce57b8961ee5fed41daf9de5d13e49d67cfe` |
| `profile16_AB.txt` | Profile 16 | `(4, 8, 6, 7)` | `84d3910d82622d67df32e116dd343db107a9183c454c6f900f16bf3e8c10a3ba` |

## Verify

```bash
python3 ../../verify_lp.py profile05_AB.txt profile16_AB.txt
```
