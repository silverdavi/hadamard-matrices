# Explicit Hadamard matrices at open orders

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25729731.svg)](https://doi.org/10.5281/zenodo.25729731)

Verified real Hadamard matrices $H \in \{-1, 1\}^{n \times n}$ satisfying $H H^{\mathsf{T}} = H^{\mathsf{T}} H = n I_n$ for orders listed as open in Table 5 of Egan, Kotsireas, London, and Ó Catháin (*Recent progress in the construction of Hadamard matrices*, `arXiv:2610.27175v3`, 13 December 2026). The self-contained manuscript [`paper/five-hadamard-matrices.pdf`](paper/five-hadamard-matrices.pdf) gives proofs, vector figures, and compact certificates for orders 3628, 3788, 4348, 5884, and 6284. [`CONSTRUCTIONS.md`](CONSTRUCTIONS.md) includes runnable builders for these five orders and order 9692.

| Order | Factorization | File | Uncompressed SHA-256 (prefix) | Status / companion |
|---:|---|---|---|---|
| `3452` | `4 × 863` | [`orders/3452/H3452.txt.gz`](orders/3452/H3452.txt.gz) | `45d381ae315ef710` | [Paper & full certificate](https://github.com/silverdavi/hadamard-3452) · [Lean 4 proof](https://github.com/silverdavi/hadamard-3452-palomar) · [Zenodo](https://doi.org/10.5281/zenodo.25674784) |
| `3628` | `4 × 907` | [`orders/3628/H3628.txt.gz`](orders/3628/H3628.txt.gz) | `2200285f17af8a1d` | Normalized matrix · [Construction & certificate](CONSTRUCTIONS.md#order-3628) |
| `3788` | `4 × 947` | [`orders/3788/H3788.txt.gz`](orders/3788/H3788.txt.gz) | `56919c8f1b527d23` | Normalized matrix · [Construction & certificate](CONSTRUCTIONS.md#order-3788) |
| `4348` | `4 × 1087` | [`orders/4348/H4348.txt.gz`](orders/4348/H4348.txt.gz) | `0f9b645f121e0e18` | Normalized matrix · [Construction & certificate](CONSTRUCTIONS.md#order-4348) |
| `5884` | `4 × 1471` | [`orders/5884/H5884.txt.gz`](orders/5884/H5884.txt.gz) | `1b30357152e362b2` | Normalized matrix · [Construction & certificate](CONSTRUCTIONS.md#order-5884) |
| `6284` | `4 × 1571` | [`orders/6284/H6284.txt.gz`](orders/6284/H6284.txt.gz) | `cdbf376e34f63840` | Normalized matrix · [Construction & certificate](CONSTRUCTIONS.md#order-6284) |
| `9692` | `4 × 2423` | [`orders/9692/H9692.txt.gz`](orders/9692/H9692.txt.gz) | `f10f467327c09101` | Normalized matrix · [Construction & certificate](CONSTRUCTIONS.md#order-9692) |

These are existence results only and make no claims about matrix inequivalence or priority over unpublished work.

## Binary Legendre pairs

Verified binary Legendre pairs $(A, B) \in \{-1, 1\}^{\ell} \times \{-1, 1\}^{\ell}$ with $\sum A = \sum B = 1$ and $\operatorname{PAF}_A(s) + \operatorname{PAF}_B(s) = -2$ for all $1 \le s < \ell$, producing bordered two-circulant Hadamard matrices of order $2\ell + 2$:

| Length | Factorization | Hadamard order | File | SHA-256 (prefix) | Notes |
|---:|---|---:|---|---|---|
| `169` | `13²` | `340` | [`legendre-pairs/169/profile05_AB.txt`](legendre-pairs/169/profile05_AB.txt) | `24402eef43e5eb02` | `H_3 + swap(99)`, Profile 5 |
| `169` | `13²` | `340` | [`legendre-pairs/169/profile16_AB.txt`](legendre-pairs/169/profile16_AB.txt) | `84d3910d82622d67` | `H_3 + swap(99)`, Profile 16 |
| `195` | `3 × 5 × 13` | `392` | [`legendre-pairs/195/AB.txt`](legendre-pairs/195/AB.txt) | `ba66f2b3b275c0c0` | `C_2² × C_3`-invariant |

Verify all Legendre pairs and their bordered Hadamard matrices with Python 3.10+ (standard library only):

```bash
python3 verify_lp.py --all
```

## Verify directly

Requires Python 3.10 or later (standard library only). Check every shipped matrix across both rows and columns:

```bash
python3 verify.py --all --both
```

Check a single file:

```bash
python3 verify.py --both orders/5884/H5884.txt.gz
```

`verify.py` verifies the $n \times n$ dimensions, the ASCII `+`/`-` alphabet, the uncompressed SHA-256 digest, and that every distinct row pair (and, with `--both`, every distinct column pair) differs in exactly $n/2$ positions.

## Independent C++17 integer check

To verify both $H H^{\mathsf{T}} = n I_n$ and $H^{\mathsf{T}} H = n I_n$ by exact integer dot products without reading Python code:

```bash
sh run_all.sh
```

`run_all.sh` checks `SHA256SUMS`, runs `verify.py --all --both`, compiles `verify_dense.cpp` (`c++ -O3 -std=c++17`), and runs it on every matrix decompressed to a temporary directory.

## File format

Each `orders/<n>/H<n>.txt.gz` decompresses to $n$ lines of $n$ ASCII `+` ($+1$) and `-` ($-1$) characters terminated by LF (`\n`). Full SHA-256 digests are listed in each order's `README.md`, and archive checksums are in `SHA256SUMS`.

## Paper

Build [`paper/five-hadamard-matrices.pdf`](paper/five-hadamard-matrices.pdf) from source (requires Python 3.10+ with NumPy/Matplotlib and `latexmk`):

```bash
python3 scripts/build_metrics.py
python3 figures/make_figures.py
cd paper && latexmk -pdf -jobname=five-hadamard-matrices main.tex
```

## Use of AI

AI coding and math agents assisted with the searches that produced these matrices and wrote the verification scripts and documentation. Every matrix in this repository passes independent deterministic checks on both $H H^{\mathsf{T}}$ and $H^{\mathsf{T}} H$.
