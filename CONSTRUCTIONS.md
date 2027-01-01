# Constructions and compact certificates (orders 3628, 3788, 4348, 5884, 6284, 9692)

Self-contained algebraic specifications, compact certificates, and standalone Python builders for six Hadamard matrices in this archive. Order `3452 = 4 * 863` is documented separately at `https://github.com/silverdavi/hadamard-3452` with a Lean 4 formalization at `https://github.com/silverdavi/hadamard-3452-palomar`.

Each builder `build_<n>() -> bytes` emits the direct algebraic array as `n` lines of `n` ASCII `+` (`+1`) and `-` (`-1`) characters terminated by LF (`\n`), total size `n * (n + 1)` bytes. Each output is Hadamard-equivalent (via row/column permutations and sign flips) to the normalized matrix stored in `orders/<n>/H<n>.txt.gz`.

| Order | Factor | Family | Dependencies | Uncompressed bytes | Construction SHA-256 |
|---:|---|---|---|---:|---|
| `3628` | `4 * 907` | Bordered GS over `F_3^2 x F_2^2 x F_5^2` (`m = 900`, `w = 28`) | Python stdlib | `13,166,012` | `49ffd9fdcc3290313915ce74708032c04acc874a7b8368b5ac9cd5d0611220e0` |
| `3788` | `4 * 947` | Bordered GS over `Z_946` (`m = 946`, `w = 4`) | Python stdlib | `14,352,732` | `4b46b59580b45cd758327f20fc14236fea357d135b9597f4a7fd7e770df5ce94` |
| `4348` | `4 * 1087` | Bordered GS over `C_2^2 x C_271` (`m = 1084`, `w = 12`) | Python stdlib | `18,909,452` | `f32207741b711236eacbbdb46fb18e91af50308030442b0d8ad2204e2d218136` |
| `5884` | `4 * 1471` | `AG(2, 7)` block matrix, GS seed `H_124` + 8 `H_120` tiles (`w = 4`) | Python stdlib | `34,627,340` | `ac76527a0e105bb4829809b97154934039fa31bf1c404c67a809ed97f2735641` |
| `6284` | `4 * 1571` | `AG(2, 7)` block matrix, Walsh-quaternionic `H_140` seed + 8 tiles (`w = 12`) | Python + NumPy | `39,494,940` | `127af7f09f1846c34023b671a12fc33aab067ae671e8fd448b6dbb4117f7e6cf` |
| `9692` | `4 * 2423` | Bordered GS over `C_4 x C_5 x F_11^2` (`m = 2420`, `w = 12`) | Python + NumPy | `93,944,556` | `8d51a641e06984d860135919f47aca1122df219e8ad0702452c4585797cc1f12` |

---

## Order 3628

`3628 = 4 * 907`.

### Math and ansatz

Group `G = F_3^2 x F_2^2 x F_5^2` of order `m = 900`, indexed as `100*z + 25*b + f` with `z = j + 3*k` (`j, k in F_3`), `b in {0, 1, 2, 3}` under XOR, and `f = x + 5*y` (`x, y in F_5`). Define the order-3 shear `A(j, k, b) = (j, k + j, sigma(b))` where `sigma = (1 2 3)`, and the order-6 map `R(x, y) = (-y, x + y)` on `F_5^2` (so `R^3 = -I`).

Impose `U` invariant under `A` and `R`, and `V` invariant under `A` and `-I`. Discovery-order words are `(U, V, V o R, V o R^2)`. `A` has 14 orbits on `(z, b)`, `R` has 5 on `f`, and `-I` has 13 on `f`, giving `14 * (5 + 13) = 252` free bits. Matrix order swaps words 0 and 1 to match the width-28 border.

The four-word periodic autocorrelation satisfies `sum_i sum_{g in G} w_i(g) w_i(g + h) = 3628 [h = 0] - K(pi h)`, where `K(z) = 4(9[z = 0] - 3[j = 0] + 1)` and `pi` projects to `F_3^2`. Word margins over the 100-point fibres are `(8, -12, 8, 4, -12, 8, 4, -12, 8)` for `U` and `(4, -2, 0, 2, -2, 0, 2, -2, 0)` for `V`, `V o R`, `V o R^2`. The `28 x 36` strips `D`, `E` and `28 x 28` corner `C` satisfy `D^T D = E^T E = T`, `D D^T = E E^T = 36 I`, `C C^T = C^T C = 28 I`, `C D + E N^T = 0`, and `C^T E + D N = 0`, giving `H H^T = H^T H = 3628 I`.

The same 252-bit orbit format is also realized over `Z/9 x F_2^2 x F_5^2` via `z -> 4*z mod 9` paired with `sigma`. Search lifted `36 -> 100 -> 300 -> 900` quotient joins (primary checkpoint `1.42e19` raw lifts reduced to `21.5e9 -> 162e6 -> 261k -> 2` hits in 23.37 s on 3 threads).

### Builder (`build_3628`)

Certificate encoding: `core_hex` is 252 bits LSB-first (`1` = `+1`; first 70 bits `U`, next 182 bits `V`). Each hex mask in `d_hex`, `e_hex` (length 28, 36 bits each) and `c_hex` (length 28, 28 bits each) encodes row `r` with bit `i` = `+1` iff `(val >> i) & 1`.

```python
def build_3628() -> bytes:
    core_hex = "365cda08eefa096d2f92a70a5439d172b4898b55cb48b0e76ae4ec1915e8a5c"
    d_hex = (
        "50bb80fff 88a87fff8 03ffebd11 fffe1dd5e 1555debdc 540abb90a d5dea76e0 "
        "bd1523f3b 230e038fc e3919f9e3 a17abe23f f52f781f1 b9e3e31ce 385cf9ce7 "
        "a81f8c588 3f2bcee62 0770285ea 1f83bd4bd 0e3f373c7 7e78c71b9 ce9dea07e "
        "c4674fcaf 8c7391870 e739f1e8c 6247f577a 70312f454 7af73aaa8 ee42aafd5"
    ).split()
    e_hex = (
        "03d79ddff 5081fff11 777fff0a1 ffc46bdf8 706ad89dc 2a383b93b 155eaaf0a "
        "bd755eb57 1c50b72fc 5e8e1f846 f8fa87fe3 f5038383f c7b9f3bce 8c63f9c62 "
        "b99fb1150 3f2315f88 e0073e3ea f1f03d40e dcbf38ebd 7e11a85c7 3babee67e "
        "a81dcfc8c cef38e118 e7189ce70 543d4557a 852a2f5d5 627723e54 ee4ef571f"
    ).split()
    c_hex = (
        "cccccce 5555554 0000008 6666662 b1e72cc eb42855 d78eb00 "
        "8d2b166 1b7ec2c be24585 7de80b0 d8b2616 e2bc17c 48e5b25 "
        "8bd07e0 2186db6 2ecb71c 845e2b5 b80de70 1268bd6 7c12bec "
        "25b8e45 e07bd80 b6d1826 c721ebc 528b4e5 0eb78d0 6b1d286"
    ).split()

    def rot(f: int) -> int:
        return (-(f // 5)) % 5 + 5 * ((f % 5 + f // 5) % 5)

    def shear(q: int) -> int:
        z, b = divmod(q, 4)
        return (4 * z % 9) * 4 + (1 + b % 3 if b else 0)

    def power(f: int, i: int) -> int:
        for _ in range(i):
            f = rot(f)
        return f

    def orbits(fun, n: int, d: int):
        rep = []
        for i in range(n):
            j, lo = i, i
            for _ in range(d):
                j = fun(j)
                if j < lo:
                    lo = j
            assert j == i
            rep.append(lo)
        return sorted(set(rep)), rep

    Q, q = orbits(shear, 36, 3)
    U, u = orbits(rot, 25, 6)
    V, v = orbits(lambda f: power(f, 3), 25, 2)
    q_idx = [Q.index(x) for x in q]
    u_idx = [U.index(x) for x in u]
    v_idx = [[V.index(v[power(f, s)]) for f in range(25)] for s in range(3)]

    code = int(core_hex, 16)
    assert 0 <= code < (1 << 252)

    def bit(k: int) -> str:
        return "+" if (code >> k) & 1 else "-"

    w_disc = [
        "".join(bit(5 * q_idx[x] + u_idx[f]) for x in range(36) for f in range(25))
    ]
    for s in range(3):
        w_disc.append(
            "".join(bit(70 + 13 * q_idx[x] + v_idx[s][f]) for x in range(36) for f in range(25))
        )
    # Matrix order swaps discovery words 0 and 1.
    w = [w_disc[1], w_disc[0], w_disc[2], w_disc[3]]

    def unpack_rows(hex_list, width: int):
        return [[1 if (int(h, 16) >> i) & 1 else -1 for i in range(width)] for h in hex_list]

    def signs(vals) -> str:
        return "".join("+" if s == 1 else "-" for s in vals)

    D_mat = unpack_rows(d_hex, 36)
    E_mat = unpack_rows(e_hex, 36)
    C_mat = unpack_rows(c_hex, 28)
    D = [signs(col) for col in zip(*D_mat)]
    E = [signs(row) for row in E_mat]
    C = [signs(row) for row in C_mat]

    def plus(i: int, j: int) -> int:
        x, y = i // 100, j // 100
        z = (x + y) % 3 + 3 * ((x // 3 + y // 3) % 3)
        return 100 * z + 25 * ((i // 25 ^ j // 25) % 4) + 5 * ((i // 5 + j // 5) % 5) + (i + j) % 5

    def neg(i: int) -> int:
        x = i // 100
        z = (-x) % 3 + 3 * ((-(x // 3)) % 3)
        return 100 * z + 25 * (i // 25 % 4) + 5 * ((-(i // 5)) % 5) + (-i) % 5

    inv = [neg(i) for i in range(900)]
    table = ((1, 1, 1, 1), (-1, 1, 1, -1), (-1, -1, 1, 1), (-1, 1, -1, 1))
    toggle = str.maketrans("+-", "-+")

    lines = []
    for c_row, e_row in zip(C, E):
        lines.append(c_row + "".join(ch * 100 for ch in e_row))
    for a in range(4):
        for i in range(900):
            parts = [D[9 * a + i // 100]]
            ii = inv[i]
            for b in range(4):
                m = w[a ^ b]
                if table[a][b] < 0:
                    m = m.translate(toggle)
                if a == b:
                    parts.append("".join(m[plus(ii, j)] for j in range(900)))
                elif a * b:
                    parts.append("".join(m[plus(i, j)] for j in range(900)))
                else:
                    parts.append("".join(m[inv[plus(i, j)]] for j in range(900)))
            lines.append("".join(parts))
    return ("\n".join(lines) + "\n").encode("ascii")
```

---

## Order 3788

`3788 = 4 * 947`.

### Math and ansatz

Goethals-Seidel core of four cyclic words of length `m = 946 = 2 * 11 * 43`, word sums `(2, 0, 0, 0)`, and combined periodic autocorrelation `-4` at all 945 nonzero shifts, bordered by width 4 (`U = [[+ + + +], [- + + -], [- - + +], [- + - +]]`, corner `U^T`, rectangles repeating each entry 946 times).

Decompose `t mod 946` into `(p, y, z) = (t mod 2, t mod 11, orbit(t mod 43))`. Under the order-3 subgroup `<6> = {1, 6, 36}` of `F_43*`, the 43 residues partition into 15 orbits: `0`, the orbits of `(1, 2, 3, 4, 5, 9, 10)`, and their negatives. The 16 rows of 15 integers encode the `Z_2`-signed fibre sums `ell` (`rows 0..7`) and the Legendre-character coefficients over `F_11` (`rows 8..15`). Each fibre has `|ell| in {1, 9, 11}`, fixing `base = [ell > 5] - [ell < -5]` and `coeff = a[8+i][z] + (1 - 2p) * a[12+i][z]`, then `entry = ell - 10*base` at `y = 0` and `base + (y/11) * (coeff/2)` for `y != 0`, multiplied by `1 - 2p`.

Found via a 42-placement Walsh `(U, V)` XOR join over `C_5 x C_3` with complementary `V`-sums `(-24, 19, 1, 3)`.

### Builder (`build_3788`)

```python
def build_3788() -> bytes:
    cert = [
        [1, -1, -1, -1, 1, -1, -1, 1, -1, -1, 1, -1, -1, -1, -1],
        [-1, 11, -11, 1, -1, 1, 1, -11, 1, 1, -1, -1, 1, 1, -1],
        [1, 1, -1, 9, 9, 1, 1, -11, 9, 1, 1, -11, -1, -1, -1],
        [1, 1, 1, -1, -1, 1, 1, 1, 1, 1, 1, -1, 1, -1, 1],
        [1, -1, 1, -1, 1, 1, -1, -1, -1, -1, 1, -1, 1, 1, 1],
        [1, -1, 1, -1, -11, 1, -1, 11, -1, -1, 1, -1, 1, 1, 1],
        [9, 1, 1, 1, -1, -1, -1, -1, -1, 1, -1, 1, -1, 1, -1],
        [9, 1, 1, 1, -1, -1, -1, -1, -1, 1, -1, 1, -1, 1, -1],
        [0, 1, -1, -2, 0, -2, 0, -1, 2, 2, 2, 0, -2, 0, 2],
        [0, 0, -2, -1, 1, 2, 0, 1, 1, 0, -2, 1, 2, 0, 2],
        [2, 2, 0, 0, 1, 2, -2, 1, 0, 0, 0, 0, -2, 0, 0],
        [0, 0, 2, 2, 0, 0, 2, 0, 0, 0, -2, -2, -2, 0, 0],
        [2, 1, -1, 0, 2, 0, -2, -1, 0, 0, 0, 2, 0, -2, 0],
        [-2, 2, 0, 1, -1, 0, -2, -1, -1, 2, 0, -1, 0, -2, 0],
        [0, 0, -2, 2, 1, 0, 0, 1, -2, -2, 2, -2, 0, 2, 2],
        [0, 2, 0, 0, -2, -2, 0, 2, 2, -2, 0, 0, 0, 2, -2],
    ]
    n = 946
    border = ((1, 1, 1, 1), (-1, 1, 1, -1), (-1, -1, 1, 1), (-1, 1, -1, 1))
    blocks = ((1, 2, 3, 4), (-2, 1, 4, -3), (-3, -4, 1, 2), (-4, 3, -2, 1))

    orbit = {0: 0}
    for j, t in enumerate((1, 2, 3, 4, 5, 9, 10), 1):
        for u in (1, 6, 36):
            orbit[(t * u) % 43] = j
            orbit[(-t * u) % 43] = j + 7
    squares = {(t * t) % 11 for t in range(1, 11)}

    words = []
    for i in range(4):
        row = []
        for t in range(n):
            p, y, z = t % 2, t % 11, orbit[t % 43]
            sign = 1 - 2 * p
            ell = cert[2 * i + p][z]
            coeff = cert[8 + i][z] + sign * cert[12 + i][z]
            assert abs(ell) in (1, 9, 11) and abs(coeff) == 2 * (abs(ell) == 1)
            base = int(ell > 5) - int(ell < -5)
            entry = ell - 10 * base if y == 0 else base + (1 if y in squares else -1) * (coeff // 2)
            row.append(sign * entry)
        words.append(row)

    assert [sum(w) for w in words] == [2, 0, 0, 0]
    for s in range(1, n):
        assert sum(w[j] * w[(j + s) % n] for w in words for j in range(n)) == -4

    def to_signs(vals) -> bytes:
        return "".join("+" if v == 1 else "-" for v in vals).encode("ascii")

    out = bytearray()
    for i in range(4):
        out += to_signs(row[i] for row in border)
        out += to_signs(v for v in border[i] for _ in range(n))
        out += b"\n"
    for i in range(4):
        prefix = to_signs(border[i])
        for r in range(n):
            out += prefix
            for k, blk in enumerate(blocks[i]):
                w = words[abs(blk) - 1]
                sgn = 1 if blk > 0 else -1
                if i == k:
                    start, step = -r, 1
                elif i == 0 or k == 0:
                    start, step = -r, -1
                else:
                    start, step = r, 1
                out += bytes(43 if w[(start + step * c) % n] == sgn else 45 for c in range(n))
            out += b"\n"
    return bytes(out)
```

---

## Order 4348

`4348 = 4 * 1087`.

### Math and ansatz

Goethals-Seidel core of four words over `J x F_271` (`J = C_2^2`, `m = 1084`) with a width-12 border. Let `6` be primitive mod `271` and `omega = 6^18 = 90` have order `15`. The multiplier `omega` cycles the first three words and fixes the fourth while acting trivially on `J`.

Because `omega` fixes every `j in J`, the four Walsh layers `t in {0, 1, 2, 3}` (character `chi_t(j) = (-1)^popcount(t & j)`) decouple. Each layer is given by `(a, b)`:
- `A_t(6^k) = eps(a, k mod 54)`, `A_t(0) = -1` for `t = 0` and `+1` otherwise.
- `B_t(6^k) = eps(b, k mod 9) * (-1)^(floor(k/9) + [t = 3])`, `B_t(0) = 2` for `t = 0` and `0` otherwise.
Here `eps(x, r) = 1 - 2 * ((x >> r) & 1)`. The four layer sequences are `(A_t(z), A_t(omega z), A_t(omega^2 z), B_t(z))`. The inverse Walsh sum over `t` is always `+-2` before dividing by `2` (except `B` at `z = 0`, giving four `+1` entries), producing binary words with margins `(11, 9, 9, 9)` three times and `(1, 1, 1, 1)` once.

Each layer satisfies `sum_{i=0..2} R(A_t, omega^i h) + R(B_t, h) = 1087 [h = 0] - 4 [t != 0]` (9 representative lags `6^0..6^8`). Inverting over `J` gives total four-word autocorrelation `4336` at `(0, 0)`, `-12` at `(0, h != 0)`, and `+4` elsewhere. Border frames `D, E` (12 rows of 16 signs each, balanced on each 4-entry `J`-block, row Gram `16 I`) pull along `J`; the corner is `-E K^T D^T / 16` where `K` replaces the words in the GS sign table by `2 I, 2 I, 2 I, 0`.

### Builder (`build_4348`)

```python
def build_4348() -> bytes:
    rows = [
        (10343533769704821, 145),
        (15714884339870484, 145),
        (14602177426313882, 19),
        (8853940382581508, 19),
    ]
    d_masks = [13110, 15450, 22124, 22940, 25546, 27814, 38342, 39594, 42652, 43372, 50490, 51798]
    e_masks = [13142, 15526, 22172, 22892, 26218, 27034, 38202, 39626, 41900, 44124, 50630, 51766]
    gs = ((1, 2, 3, 4), (-2, 1, 4, -3), (-3, -4, 1, 2), (-4, 3, -2, 1))

    def sgn(m: int, i: int) -> int:
        return 1 - 2 * ((m >> i) & 1)

    log6 = {pow(6, k, 271): k for k in range(270)}
    assert len(log6) == 270

    def make_word(i: int):
        w = []
        for j in range(4):
            for z in range(271):
                if z == 0:
                    w.append(1 if i == 3 or j == 0 else -1)
                    continue
                k = log6[z]
                val = 0
                for t, (a, b) in enumerate(rows):
                    if i != 3:
                        x = sgn(a, (k + 18 * i) % 54)
                    else:
                        x = sgn(b, k % 9) * (-1 if k % 18 >= 9 else 1) * (-1 if t == 3 else 1)
                    val += x * (-1 if (j & t).bit_count() % 2 else 1)
                assert abs(val) == 2
                w.append(val // 2)
        return w

    words = [make_word(i) for i in range(4)]
    for i, w in enumerate(words):
        margins = [sum(w[j * 271 : (j + 1) * 271]) for j in range(4)]
        assert margins == ([11, 9, 9, 9] if i < 3 else [1, 1, 1, 1])

    def enc(vals) -> bytes:
        return bytes(43 if x == 1 else 45 for x in vals)

    def corner(dm: int, em: int) -> int:
        v = -sum(
            sgn(dm, 4 * i + j) * sgn(em, 4 * k + j) * (2 if abs(gs[i][k]) != 4 else 0) * (1 if gs[i][k] > 0 else -1)
            for i in range(4) for j in range(4) for k in range(4)
        )
        assert abs(v) == 16
        return v // 16

    def build_seq(a: int, j: int, sg: int) -> bytes:
        w = words[abs(a) - 1]
        s = 1 if a > 0 else -1
        return enc(w[271 * j + (sg * z) % 271] * s for z in range(271)) * 2

    seq = {(a, j, sg): build_seq(a, j, sg) for row in gs for a in row for j in range(4) for sg in (-1, 1)}
    out = bytearray()
    for em in e_masks:
        out += enc(corner(dm, em) for dm in d_masks)
        out += b"".join(enc([sgn(em, i)]) * 271 for i in range(16))
        out += b"\n"
    for i in range(4):
        for j in range(4):
            prefix = enc(sgn(dm, 4 * i + j) for dm in d_masks)
            for z in range(271):
                out += prefix
                for k, a in enumerate(gs[i]):
                    sg = -1 if i != k and not (i * k) else 1
                    r = (-z if i == k else z) % 271
                    for t in range(4):
                        out += seq[(a, j ^ t, sg)][r : r + 271]
                out += b"\n"
    return bytes(out)
```

---

## Order 5884

`5884 = 4 * 1471`.

### Math and ansatz

Affine-plane block matrix over `F_7^2` (`49` points) with a width-4 bordered order-124 Goethals-Seidel seed `[[B_0, T], [L, K]]` on the diagonal and eight order-120 Goethals-Seidel tiles `B_j = G(v_j)` (`1 <= j <= 8`) on the directions `0..6, infinity` of `AG(2, 7)`. Total order: `49 * 120 + 4 = 5884`.

Each quadruple `x` of length-30 cyclic words has autocorrelation `A(x)_s = sum_{i=0..3} sum_{t=0..29} x_i(t) x_i(t+s)` and sums `sigma(x)`. Setting `d = u - sum_j v_j`, the 36-word certificate satisfies:
- `sigma(u) = sigma(d) = (2, 0, 0, 0)`
- `A(u) = 124 delta_0 - 4 * 1`
- `A(d) = 144 delta_0 - 140 delta_15`
- `A(v_j) = 120 delta_0` and `A(d + 7 v_j) = 5884 delta_0` for all `1 <= j <= 8`.

With `U = I_4 x 1_30`, `W = H_2^(x 2)` (`++++, +-+-, ++--, +--+`), `T = U W`, `L = (J_4 - 2 I_4) U^T`, and `K = W diag(-1, 1, 1, 1)`, the interior equals `I_49 x G(d) + sum_j P_j x B_j` where `P_j` is the parallel-class indicator (`P_j^2 = 7 P_j`, `P_i P_j = J_49`). The eight orthogonal rank-6 projections `P_j / 7` exhaust `1_49^perp`, and the constant vector pairs with the border to close `H H^T = 5884 I`. Search separated alternating and periodic `Z_30` components and closed periodic signs via a 22-bit binary linear quotient.

### Builder (`build_5884`)

Each entry is a 30-bit integer mask in hex; bit `t` (LSB-first) is `+1` iff set, `-1` otherwise. Row 0 is `u`; rows `1..8` are `v_1..v_8` for slopes `0..6, infinity`.

```python
def build_5884() -> bytes:
    hex_rows = [
        "0950fb37 1c93cd0e 2f795068 2f510dc5",
        "297bb490 10196305 0abb1cf9 26f87d11",
        "2e46cb64 2fc54461 31a5e7aa 3943f73f",
        "2e3129cd 0d5014c8 2b205e2c 368605c7",
        "0a9ec356 16077526 243e7a02 04191a61",
        "15b478a3 2c729b87 247400d4 0becc482",
        "11493f2b 08ce0edf 1a47fdd7 1d2b8b9e",
        "3f2051b5 33bdab3e 1ddac378 2f3472e8",
        "11df061b 36aaf97b 17c99023 12d388ec",
    ]
    words = [
        [tuple(2 * ((int(w, 16) >> i) & 1) - 1 for i in range(30)) for w in line.split()]
        for line in hex_rows
    ]

    def ac(x):
        return [sum(w[i] * w[(i + s) % 30] for w in x for i in range(30)) for s in range(30)]

    def combine(*terms):
        return [[sum(scale * x[r][t] for scale, x in terms) for t in range(30)] for r in range(4)]

    u, *v = words
    d = combine((1, u), *((-1, t) for t in v))
    assert [sum(w) for w in u] == [sum(w) for w in d] == [2, 0, 0, 0]
    assert ac(u) == [120] + [-4] * 29
    assert ac(d) == [144] + [0] * 14 + [-140] + [0] * 14
    for t in v:
        assert ac(t) == [120] + [0] * 29
        assert ac(combine((1, d), (7, t))) == [5884] + [0] * 29

    labels = ((1, 2, 3, 4), (-2, 1, 4, -3), (-3, -4, 1, 2), (-4, 3, -2, 1))

    def gs(x):
        rows = []
        for i in range(4):
            for r in range(30):
                y = bytearray()
                for j, m in enumerate(labels[i]):
                    for c in range(30):
                        k = c - r if i == j else -r - c if i * j == 0 else r + c
                        y.append(43 if m * x[abs(m) - 1][k % 30] > 0 else 45)
                rows.append(bytes(y))
        return rows

    blocks = [gs(x) for x in words]
    points = [(a, b) for a in range(7) for b in range(7)]

    def slot(dx: int, dy: int) -> int:
        if dx == 0:
            return 8 if dy else 0
        return 1 + (dy * pow(dx, -1, 7)) % 7

    walsh = (b"++++", b"+-+-", b"++--", b"+--+")
    out = bytearray()
    for a, b in points:
        indices = [slot(c - a, e - b) for c, e in points]
        for r in range(120):
            out += b"".join(blocks[k][r] for k in indices) + walsh[r // 30] + b"\n"
    for i in range(4):
        strip = b"".join((b"-" if i == j else b"+") * 30 for j in range(4))
        out += strip * 49 + b"-" + walsh[i][1:] + b"\n"
    return bytes(out)
```

---

## Order 6284

`6284 = 4 * 1571`.

### Math and ansatz

Affine-plane block matrix over `F_7^2` (`49` points) with a width-12 bordered order-140 seed `[[X, Y], [Z, C]]` (`X` is `128 x 128`, `C` is `12 x 12`) and eight `128 x 128` direction blocks `B_s` (`s = 0..6, infinity`). Total order: `49 * 128 + 12 = 6284`.

The integer tensors `T, D, V_0..V_7` have shape `8 x 4 x 4` with `T - D = sum_s V_s`, developed linearly into `X, Delta, B_s`. Apply `W_4` to the last axis to get 16 modes `(lambda, h)` (`0 <= 4*lambda + h < 16`). Split the 8 coordinates into even/odd quaternions `a, b`; use `[[L(a), L(b)], [L(b), L(a)]]` for `lambda = 0` and `[[L(a), R(b)], [R(b)^T, -L(a)^T]]` for `lambda != 0`, then apply `W_16 / 8` and develop over `F_2^4` (`u XOR v`).

Equal sector energies `(32, 32, 32, 32)` fail mod 5 at mode `(2, 3)`: `d = (-3, 0, -5, 0, 5, 0, 0, 0)` forces `d . x = 54 - 7n` and `x_0 + n == 2 (mod 5)`, so `n = 8` everywhere gives `sum x_0 = -8 != +2`. Redistributing middle-sector energies across directions as `2x(32, 24, 40, 32)`, `2x(32, 32, 32, 32)`, and `4x(32, 36, 28, 32)` (total 256 per sector) yields `(Delta + 7 B_s)(Delta + 7 B_s)^T = 6284 I_128` for all 8 directions and `A A^T = 6284 I_140` for `A = [[7X - 6 Delta, 7Y], [7Z, C]]`.

### Builder (`build_6284`)

Requires NumPy.

```python
def build_6284() -> bytes:
    import json
    import numpy as np

    cert_json = """
{
  "T": [[[2,-1,-1,1],[0,-1,-1,-1],[0,-1,1,1],[0,1,-1,1]],[[0,0,0,0],[0,0,0,0],[0,0,0,0],[-2,-2,-2,2]],[[1,0,0,-2],[-1,-2,0,0],[-1,0,2,0],[-1,0,0,0]],[[0,0,0,2],[0,0,0,0],[-2,2,0,0],[0,0,-2,0]],[[0,1,1,1],[0,-1,1,1],[0,-1,-1,1],[-2,-1,1,-1]],[[0,0,0,-2],[0,0,0,0],[-2,0,-2,0],[0,-2,0,0]],[[0,0,0,0],[-2,-2,-2,2],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[0,0,-2,2],[-2,-2,0,0],[0,0,0,0]]],
  "D": [[[1,0,0,0],[-1,0,0,0],[-1,-2,2,-2],[-1,0,0,0]],[[0,0,0,0],[2,2,0,0],[0,0,-2,-2],[0,0,0,0]],[[1,0,0,0],[-1,-2,0,0],[-1,0,2,-2],[-1,0,0,0]],[[0,0,0,0],[0,0,0,0],[-2,2,-2,2],[0,0,0,0]],[[1,0,0,0],[-3,2,0,0],[1,0,-2,2],[-1,0,0,0]],[[0,0,0,0],[0,0,-2,-2],[-2,2,-4,0],[0,0,0,0]],[[0,0,0,0],[-2,-2,-2,2],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[0,0,-2,2],[-2,-2,0,0],[0,0,0,0]]],
  "V": [[[[0,0,0,0],[0,0,0,0],[2,0,-2,0],[0,-2,0,2]],[[-2,-2,2,-2],[0,0,0,0],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[-2,0,0,0],[0,2,-2,0],[0,0,0,-2]],[[2,0,-2,0],[0,0,0,0],[0,0,0,0],[0,-2,0,-2]],[[0,0,0,0],[-2,0,0,0],[0,0,2,-2],[0,2,0,0]],[[0,2,0,2],[0,0,0,0],[0,0,2,0],[2,0,0,0]],[[0,0,0,0],[-2,-2,-2,2],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[0,0,0,0],[2,2,0,2],[0,0,-2,0]]],[[[0,0,0,0],[0,0,0,0],[2,0,0,2],[0,2,-2,0]],[[0,2,2,0],[0,0,0,0],[0,0,0,0],[2,0,0,2]],[[0,0,0,0],[-2,0,0,0],[0,0,-2,2],[0,-2,0,0]],[[-2,-2,-2,2],[0,0,0,0],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[-2,0,0,0],[0,-2,0,-2],[0,0,2,0]],[[2,0,0,-2],[0,0,0,0],[0,0,2,0],[0,2,0,0]],[[0,0,0,0],[-2,-2,-2,2],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[0,0,0,0],[2,2,-2,0],[0,0,0,-2]]],[[[0,0,2,2],[-2,0,0,0],[0,2,0,0],[0,0,0,0]],[[0,0,0,0],[0,0,-2,0],[0,0,0,2],[-2,-2,0,0]],[[0,0,0,0],[2,0,0,0],[0,0,-2,2],[0,2,0,0]],[[2,-2,0,0],[0,0,0,0],[0,0,0,0],[0,0,-2,2]],[[0,0,-2,-2],[0,0,0,0],[2,0,0,0],[0,-2,0,0]],[[-2,2,0,0],[0,0,0,0],[0,0,-2,0],[0,0,0,-2]],[[0,0,0,0],[0,0,-2,0],[2,2,0,0],[0,0,0,2]],[[0,0,0,0],[2,2,2,-2],[0,0,0,0],[0,0,0,0]]],[[[1,-1,-1,1],[1,1,-1,-1],[-1,-1,1,-1],[1,-1,-1,-1]],[[-2,0,-2,0],[0,-2,0,-2],[0,0,0,0],[0,0,0,0]],[[0,2,0,-2],[-2,0,-2,0],[0,0,0,0],[0,0,0,0]],[[2,0,2,0],[0,0,0,0],[0,0,0,2],[0,2,0,0]],[[-1,-1,1,1],[1,-1,-1,1],[-1,-1,1,-1],[-1,1,1,1]],[[0,0,0,0],[0,0,0,0],[0,-2,2,0],[2,0,0,2]],[[0,0,0,0],[0,0,0,0],[0,-2,-2,0],[-2,0,0,2]],[[0,0,0,0],[0,-2,0,2],[0,0,2,0],[-2,0,0,0]]],[[[0,2,0,-2],[0,0,-2,0],[0,0,0,0],[-2,0,0,0]],[[0,-2,0,-2],[-2,0,2,0],[0,0,0,0],[0,0,0,0]],[[0,-2,0,0],[0,0,0,0],[0,0,2,-2],[2,0,0,0]],[[0,2,0,0],[0,0,-2,0],[0,0,0,-2],[-2,0,0,0]],[[0,0,0,2],[2,0,2,0],[0,2,0,0],[0,0,0,0]],[[0,0,0,2],[0,0,2,0],[0,0,0,0],[-2,-2,0,0]],[[0,0,0,0],[0,0,2,0],[-2,-2,0,0],[0,0,0,-2]],[[0,0,0,0],[-2,0,0,0],[0,-2,0,0],[0,0,-2,2]]],[[[0,-2,0,-2],[0,0,2,0],[0,0,0,0],[2,0,0,0]],[[0,-2,0,2],[0,0,0,0],[0,0,2,0],[-2,0,0,0]],[[0,0,0,2],[0,0,2,0],[0,-2,0,0],[-2,0,0,0]],[[0,2,0,0],[0,0,0,0],[0,0,2,0],[2,0,0,2]],[[0,2,0,0],[2,0,0,0],[0,0,-2,2],[0,0,0,0]],[[0,0,0,-2],[-2,0,0,0],[0,0,0,0],[0,-2,2,0]],[[0,0,0,0],[2,2,2,-2],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[0,0,0,2],[-2,-2,0,0],[0,0,2,0]]],[[[0,0,-2,2],[2,0,0,0],[0,0,0,0],[0,2,0,0]],[[2,2,0,0],[0,0,0,2],[0,0,0,0],[0,0,-2,0]],[[0,0,0,-2],[2,0,0,0],[0,-2,2,0],[0,0,0,0]],[[-2,0,0,0],[0,-2,2,0],[0,0,0,-2],[0,0,0,0]],[[0,0,2,0],[2,0,0,0],[0,0,0,2],[0,-2,0,0]],[[0,-2,0,0],[2,0,0,2],[0,0,0,0],[0,0,-2,0]],[[0,0,0,0],[0,0,0,0],[0,2,2,0],[2,0,0,-2]],[[0,0,0,0],[0,0,0,-2],[-2,0,0,0],[0,2,2,0]]],[[[0,0,0,0],[0,-2,0,0],[-2,0,0,2],[0,0,2,0]],[[2,2,-2,2],[0,0,0,0],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[2,0,0,0],[0,2,2,0],[0,0,0,2]],[[-2,0,2,0],[0,2,0,0],[0,0,0,0],[0,0,0,-2]],[[0,0,0,0],[0,-2,0,0],[-2,0,0,0],[0,0,-2,-2]],[[0,-2,0,-2],[0,0,0,0],[0,0,-2,0],[-2,0,0,0]],[[0,0,0,0],[2,2,2,-2],[0,0,0,0],[0,0,0,0]],[[0,0,0,0],[0,0,-2,0],[0,0,0,-2],[2,-2,0,0]]]]
}
"""

    def walsh(n: int):
        return np.array([[(-1) ** ((i & j).bit_count()) for j in range(n)] for i in range(n)], dtype=np.int64)

    Z, W = walsh(4), walsh(16)
    E = np.array([1, 1, 1, 0], dtype=np.int64)

    def quat(a, right: bool = False):
        i, j, k, s = a
        r = -1 if right else 1
        return np.array([[s, i, j, k], [-i, s, r * k, -r * j], [-j, -r * k, s, r * i], [-k, r * j, -r * i, s]])

    def develop(t):
        modes = []
        for h, v in enumerate((t @ Z).transpose(1, 2, 0).reshape(16, 8)):
            A = quat(v[::2])
            B = quat(v[1::2], right=(h >= 4))
            modes.append(np.block([[A, B], [B, A]]) if h < 4 else np.block([[A, B], [B.T, -A.T]]))
        y = W @ np.array(modes).reshape(16, 64)
        assert (y % 8 == 0).all()
        coeff = (y // 8).reshape(16, 8, 8)
        idx = np.arange(16)
        return coeff[idx[:, None] ^ idx].transpose(2, 0, 3, 1).reshape(128, 128)

    def border(t):
        h = walsh(8)
        mark = (t[:, 0, :].reshape(4, 8) @ h == E[:, None]).all(axis=0)
        assert mark.sum() == 3
        m = np.zeros((12, 12), dtype=np.int64)
        for j in range(3):
            a = (j + 1) % 3
            m[[j, 3 + j, 6 + a, 9 + a], 4 * j : 4 * j + 4] = Z
        n = m.copy()
        n[9:] *= -1
        corner = -(n.T @ np.kron(quat(E), np.eye(3, dtype=np.int64)) @ m).T
        assert (corner % 2 == 0).all()
        u = np.zeros((128, 12), dtype=np.int64)
        for i in range(4):
            for g in range(2):
                a = 16 * (i + 4 * g)
                u[a : a + 16, 3 * i : 3 * i + 3] = h[np.arange(16) % 4 + 4 * g][:, mark]
        return u @ n, (u @ m).T, corner // 2

    def ortho(a, p: int):
        assert np.array_equal(a @ a.T, p * np.eye(len(a), dtype=np.int64))

    c = json.loads(cert_json)
    t, d, v = (np.array(c[k], dtype=np.int64) for k in ("T", "D", "V"))
    assert np.array_equal(t - d, v.sum(axis=0))
    assert ((v * v).sum(axis=(1, 3)).sum(axis=0) == 256).all()

    x, delta = develop(t), develop(d)
    y, z, corner = border(t)
    seed = np.block([[x, y], [z, corner]])
    assert (np.abs(seed) == 1).all()
    ortho(seed, 140)
    blocks = [develop(w) for w in v]
    assert np.array_equal(x - sum(blocks), delta)
    for blk in blocks:
        assert (np.abs(blk) == 1).all()
        ortho(delta + 7 * blk, 6284)
    ortho(np.block([[7 * x - 6 * delta, 7 * y], [7 * z, corner]]), 6284)

    a = np.empty((6284, 6284), dtype=np.int8)
    a[-12:, -12:] = corner
    for i in range(49):
        rs = slice(128 * i, 128 * (i + 1))
        a[rs, -12:] = y
        a[-12:, rs] = z
        for j in range(49):
            dx, dy = (j - i) % 7, (j // 7 - i // 7) % 7
            slope = dy * pow(dx, -1, 7) % 7 if dx else 7
            a[rs, 128 * j : 128 * (j + 1)] = x if i == j else blocks[slope]
    assert (np.abs(a) == 1).all()
    return b"".join(np.where(row == 1, 43, 45).astype("u1").tobytes() + b"\n" for row in a)
```

---

## Order 9692

`9692 = 4 * 2423`.

### Math and ansatz

Goethals-Seidel core of four sign words on `G = C_4 x C_5 x F_11^2` (`m = 2420`) with a width-12 border. Index a point by `(a, t, x, y)` with `y` varying fastest. In the plane use the twelve representatives `(0, -1)` and `(1, s)` for `s = 0..10`. Each punctured line splits into two sets of five points according as the multiplier of its representative is a square or a nonsquare.

Write `z_a` for the four words on slice `a`. The cyclic coordinate gives two real components `X = (z_0 + z_1 + z_2 + z_3)/2` and `U = (z_0 - z_1 + z_2 - z_3)/2` and a conjugate pair represented by `Z = (z_0 - z_2 + i(z_1 - z_3))/2`. The summed periodic autocorrelations are `R(X) = R(Z) = 2423 delta - 4` and `R(U) = 2423 delta`, with conjugation in `R(Z)`. Only `X` distinguishes the two sets on a line. On nine lines the two values of `X` differ in a single entry at `t = 0`. The inverse pairs of signs are `(X + U)/2 ± Re Z` and `(X - U)/2 ± Im Z`.

Equivalently, at a shift `h = (a, t, x, y)` the four-word autocorrelation is `9692 [h = 0] + d_a` with `d = (-12, -4, 4, -4)`. The slice sums of word `j` are `2 [j > 0] [a = 0] + b_j (-1)^a` with `b = (9, -11, -19, -9)`. The builder checks all 2420 shifts and all 16 sums.

Let `E` be the order-9680 Goethals-Seidel array below. The rows of `V` satisfy `-4 (V V^T)_{a,b} = d_{b-a}`. Repeating each row 605 times in each of four diagonal blocks gives `W`. Commutativity of group convolution and reversal by inversion cancel the off-diagonal blocks of `E E^T`, giving `E E^T = 9692 I - 4 W W^T`. The columns of `V` are orthogonal to `(1, -1, 1, -1)`. Inversion interchanges the last two columns, so the slice sums give `E W = 2 W Q R` with the permutation `Q` below.

Take `H = [[E, W Q P], [(W M)^T, K]]`. The Walsh blocks give `M^T M = P P^T = 4 I` and `K K^T = 12 I`. The upper-right block of `H H^T` is `W Q (2 R M + P K^T) = 0`, and the lower-right block is `2420 M^T M + K K^T = 9692 I`.

### Builder (`build_9692`)

Requires NumPy. The 250-byte certificate consists of 25 records of 80 bits each, MSB-first (`1` = `+1`), indexed by word, then `a`, then `t`. The first record is the origin. Each remaining pair gives the square and nonsquare records of one line in the order above.

```python
def build_9692() -> bytes:
    import numpy as np

    core_hex = """
        1d595e559abc9d4ee171
        bcd5e41c8d8eb22f7eb2 bcd5e41c8d8eb2273ca2
        10f8dcd23eaff1d95bc1 10f8dcd23eaff1d95bc1
        a8541f7bb28b4e45831c a8541739a28b4e45831c
        c63b177d3144857c5eba 421a177d3144857c5eba
        48a8a18588281d72b82f 48a8a9c798281d72b82f
        2fafca627b95e3dec2cf 2fafca627b95e3dec2cf
        d75d387efed728872425 d75d303ceed728872425
        f5fa4d85db31ac92a124 f5fa4d85db31ac9ae334
        3a0321a5647985101d4b 3a0321a5647985185f5b
        1346ead04678dbe0a371 9767ead04678dbe0a371
        efa9f2438d76542db5d4 6b88f2438d76542db5d4
        892217ba50827aea6c4b 892217ba50827aea6c4b
    """
    bits = np.unpackbits(np.frombuffer(bytes.fromhex(core_hex), dtype=np.uint8))
    records = 2 * bits.reshape(25, 4, 4, 5).astype(np.int8) - 1
    index = np.zeros((11, 11), dtype=int)
    rays = [(0, -1)] + [(1, s) for s in range(11)]
    for i, (x, y) in enumerate(rays):
        for k in range(1, 11):
            index[k*x % 11, k*y % 11] = 1 + 2*i + int(pow(k, 5, 11) != 1)
    assert np.array_equal(np.bincount(index.ravel()), [1] + [5] * 24)
    f = records[index].transpose(2, 3, 4, 0, 1).copy()
    shape = (4, 5, 11, 11)
    margins = np.outer([9, -11, -19, -9], [1, -1, 1, -1])
    margins[1:, 0] += 2
    assert np.array_equal(f.sum(axis=(2, 3, 4)), margins)
    for h in np.ndindex(shape):
        corr = (f * np.roll(f, h, axis=(1, 2, 3, 4))).sum(dtype=np.int64)
        assert corr == 9692 * (not any(h)) + (-12, -4, 4, -4)[h[0]]

    coords = np.indices(shape, dtype=np.int32).reshape(4, -1)
    delta = np.zeros((2420, 2420), dtype=np.int32)
    for x, p in zip(coords, shape):
        delta *= p
        delta += (x[None, :] - x[:, None]) % p
    neg = np.ravel_multi_index(tuple(-coords), shape, mode="wrap")
    A, B, C, D = f.reshape(4, -1)[:, delta]

    def rev(a):
        return a[:, neg]

    E = np.block([
        [A,       rev(B),    rev(C),    rev(D)],
        [-rev(B), A,         rev(D.T), -rev(C.T)],
        [-rev(C), -rev(D.T), A,         rev(B.T)],
        [-rev(D), rev(C.T), -rev(B.T),  A],
    ])
    V = np.array([[1, 1, 1], [1, 1, -1], [1, -1, -1], [1, -1, 1]])
    W = np.kron(np.eye(4, dtype=int), np.repeat(V, 605, axis=0))
    I = np.eye(3, dtype=int)
    Q = np.kron(np.eye(4, dtype=int), I[[0, 2, 1]])
    R = np.kron([[0, 1, 1, 1], [-1, 0, 1, -1], [-1, -1, 0, 1], [-1, 1, -1, 0]], I)
    M = np.zeros((12, 12), dtype=int)
    for j in range(3):
        k = (j + 1) % 3
        M[[j, 3+j, 6+k, 9+k], 4*j:4*j+4] = [
            [1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]
        ]
    P = M.copy()
    P[9:] *= -1
    K = -(P.T @ R @ M).T // 2
    eye = np.eye(12, dtype=int)
    assert np.array_equal(M.T @ M, 4 * eye) and np.array_equal(P @ P.T, 4 * eye)
    assert np.array_equal(K @ K.T, 12 * eye) and not (2 * R @ M + P @ K.T).any()
    assert np.array_equal(E @ W, 2 * W @ Q @ R)
    H = np.block([[E, (W @ Q @ P).astype(np.int8)],
                  [(W @ M).T.astype(np.int8), K.astype(np.int8)]])
    assert H.shape == (9692, 9692) and (np.abs(H) == 1).all()
    return b"".join((44 - row).astype("u1").tobytes() + b"\n" for row in H)
```

To reproduce the normalized file, apply two successive calls to `permutation(9692)` from one `np.random.RandomState(9692)` to the rows and columns of the direct array, respectively. Multiply each row by its first entry, then each column by its first entry.

---

## One-shot extraction and verification

Run this against `CONSTRUCTIONS.md` (requires Python 3.10+ and NumPy for `6284`, `9692`, and the matrix Gram check):

```python
import hashlib, re
from pathlib import Path
import numpy as np

EXPECTED = {
    3628: "49ffd9fdcc3290313915ce74708032c04acc874a7b8368b5ac9cd5d0611220e0",
    3788: "4b46b59580b45cd758327f20fc14236fea357d135b9597f4a7fd7e770df5ce94",
    4348: "f32207741b711236eacbbdb46fb18e91af50308030442b0d8ad2204e2d218136",
    5884: "ac76527a0e105bb4829809b97154934039fa31bf1c404c67a809ed97f2735641",
    6284: "127af7f09f1846c34023b671a12fc33aab067ae671e8fd448b6dbb4117f7e6cf",
    9692: "8d51a641e06984d860135919f47aca1122df219e8ad0702452c4585797cc1f12",
}

md = Path("CONSTRUCTIONS.md").read_text(encoding="utf-8")
ns = {}
for block in re.findall(r"```python\n(.*?)```", md, flags=re.S):
    if "def build_" in block:
        exec(block, ns)

for n, want_sha in EXPECTED.items():
    raw = ns[f"build_{n}"]()
    assert len(raw) == n * (n + 1)
    got_sha = hashlib.sha256(raw).hexdigest()
    assert got_sha == want_sha, (n, got_sha, want_sha)
    buf = np.frombuffer(raw, dtype=np.uint8).reshape(n, n + 1)
    assert np.all(buf[:, -1] == 10)
    chars = buf[:, :n]
    assert np.all((chars == 43) | (chars == 45))
    h = np.where(chars == 43, np.float32(1), np.float32(-1))
    eye = np.float32(n) * np.eye(n, dtype=np.float32)
    assert np.array_equal(h @ h.T, eye) and np.array_equal(h.T @ h, eye)
    print(f"PASS {n}: sha256={got_sha}, HH^T = H^TH = {n} I")
```
