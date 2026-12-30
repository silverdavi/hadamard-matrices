"""Build paper/metrics.json, paper/macros.tex, and paper/tables/*.tex from CONSTRUCTIONS.md.

Single source of truth for every number, spectrum, energy table, checksum, and certificate
table in paper/five-hadamard-matrices.pdf.
"""
from __future__ import annotations

import ast
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
CONSTRUCTIONS_MD = ROOT / "CONSTRUCTIONS.md"
PAPER_DIR = ROOT / "paper"
TABLES_DIR = PAPER_DIR / "tables"

TABLE5_ORDERS = sorted(
    [4 * p for p in (
        863, 907, 947, 971, 1019, 1087, 1187, 1259, 1319, 1327, 1367, 1423, 1427,
        1439, 1451, 1471, 1487, 1499, 1559, 1567, 1571, 1579, 1583, 1619, 1663, 1667,
        1747, 1787, 1831, 1847, 1871, 1907, 1979, 1987, 2027, 2039, 2063, 2087, 2099,
        2203, 2207, 2251, 2287, 2339, 2347, 2371, 2383, 2399, 2423, 2459,
    )]
    + [12 * p for p in (419, 479, 571, 643)]
    + [20 * 419]
    + [28 * p for p in (167, 283, 347)]
    + [44 * 179]
    + [52 * p for p in (167, 179)]
)

MATH74_ORDERS = [
    3452, 3628, 3788, 4076, 4348, 4748,
    5276, 5468, 5692, 5708, 5756, 5804, 5884, 5948, 5996,
    6236, 6268, 6284, 6316, 6332, 6476, 6652, 6988,
    7148, 7324, 7388, 7484, 7628, 7716, 7916, 7924, 7948,
    8108, 8156, 8252, 8348, 8380, 8396, 8812, 8828,
    9004, 9148, 9356, 9388, 9484, 9596, 9692, 9716, 9836,
]

PRIOR_CLOSED = [3452]
NEW_ORDERS = [3628, 3788, 4348, 5884, 6284]
EXPECTED_CONST_SHA = {
    3628: "49ffd9fdcc3290313915ce74708032c04acc874a7b8368b5ac9cd5d0611220e0",
    3788: "4b46b59580b45cd758327f20fc14236fea357d135b9597f4a7fd7e770df5ce94",
    4348: "f32207741b711236eacbbdb46fb18e91af50308030442b0d8ad2204e2d218136",
    5884: "ac76527a0e105bb4829809b97154934039fa31bf1c404c67a809ed97f2735641",
    6284: "127af7f09f1846c34023b671a12fc33aab067ae671e8fd448b6dbb4117f7e6cf",
}

META = {
    3628: {"family": "Bordered GS", "group": r"\mathbb{F}_3^2 \times \mathbb{F}_2^2 \times \mathbb{F}_5^2", "m": 900, "border": 28, "cert_desc": "252-bit core + border"},
    3788: {"family": "Bordered GS", "group": r"\mathbb{Z}_{946}", "m": 946, "border": 4, "cert_desc": "630 B (16 × 15 ints)"},
    4348: {"family": "Bordered GS", "group": r"C_2^2 \times C_{271}", "m": 1084, "border": 12, "cert_desc": "4 pairs + 24 masks"},
    5884: {"family": r"$\mathrm{AG}(2,7)$ GS", "group": r"\mathbb{F}_7^2 \text{ on } \mathbb{Z}_{30}", "m": 120, "border": 4, "cert_desc": "36 hex words (324 B)"},
    6284: {"family": r"$\mathrm{AG}(2,7)$ Walsh-Q", "group": r"\mathbb{F}_7^2 \text{ on } \mathbb{F}_2^4", "m": 128, "border": 12, "cert_desc": "3,610 B tensor JSON"},
}


def load_builders(md_text: str) -> dict[str, str]:
    blocks = {}
    for block in re.findall(r"```python\n(.*?)```", md_text, flags=re.S):
        m = re.search(r"def (build_\d+)\(", block)
        if m:
            blocks[m.group(1)] = block
    return blocks


def extract_literals(code: str, names: tuple[str, ...]) -> dict:
    tree = ast.parse(code)
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name in names:
                out[name] = ast.literal_eval(node.value)
    return out


def verify_matrix(raw: bytes, n: int) -> None:
    assert len(raw) == n * (n + 1), (n, len(raw))
    buf = np.frombuffer(raw, dtype=np.uint8).reshape(n, n + 1)
    assert np.all(buf[:, -1] == 10)
    chars = buf[:, :n]
    assert np.all((chars == 43) | (chars == 45))
    h = np.where(chars == 43, np.float32(1), np.float32(-1))
    eye = np.float32(n) * np.eye(n, dtype=np.float32)
    assert np.array_equal(h @ h.T, eye) and np.array_equal(h.T @ h, eye), f"Gram failed for {n}"


def compute_spectrum_from_matrix(raw: bytes, n: int, w: int, m: int) -> dict[str, int]:
    """Compute nonzero-shift 4-word autocorrelation distribution directly from diagonal core blocks."""
    buf = np.frombuffer(raw, dtype=np.uint8).reshape(n, n + 1)[:, :n]
    h = np.where(buf == 43, np.int32(1), np.int32(-1))
    # For bordered GS: core starts at (w, w); KK^T = N I - (4m/|Q|) P T P^T.
    # For every nonzero shift h != 0, entry (0, h) of sum_i A_i A_i^T is the diagonal block Gram.
    core = h[w:, w:]
    # Exact inner product of row 0..m-1 with each other inside K K^T equals sum_i A_i A_i^T.
    # Using row 0 against rows 1..m-1 gives exact shifts (since blocks are group-invariant).
    f0 = core[0:1, :].astype(np.float32)
    fb = core[1:m, :].astype(np.float32)
    vals = (fb @ f0.T).ravel().astype(int)
    counts = Counter(int(v) for v in vals)
    return {str(k): counts[k] for k in sorted(counts)}


def extract_cert_3628(code: str) -> dict:
    # core_hex, d_hex, e_hex, c_hex
    core_m = re.search(r'core_hex\s*=\s*"([0-9a-f]+)"', code)
    assert core_m
    def grab_hex_list(var: str) -> list[str]:
        m = re.search(rf'{var}\s*=\s*\((.*?)\)\.split\(\)', code, flags=re.S)
        assert m, var
        return " ".join(re.findall(r'"([^"]+)"', m.group(1))).split()
    return {
        "core_hex": core_m.group(1),
        "d_hex": grab_hex_list("d_hex"),
        "e_hex": grab_hex_list("e_hex"),
        "c_hex": grab_hex_list("c_hex"),
    }


def extract_cert_3788(code: str) -> list[list[int]]:
    return extract_literals(code, ("cert",))["cert"]


def extract_cert_4348(code: str) -> dict:
    return extract_literals(code, ("rows", "d_masks", "e_masks"))


def extract_cert_5884(code: str) -> list[str]:
    return extract_literals(code, ("hex_rows",))["hex_rows"]


def extract_cert_6284(code: str) -> dict:
    m = re.search(r'cert_json\s*=\s*"""(.*?)"""', code, flags=re.S)
    assert m
    return json.loads(m.group(1))


def fmt_int(x: int) -> str:
    return f"{x:,}"


def write_tables(metrics: dict) -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Summary table
    lines = [
        r"\begin{table}[tbp]",
        r"  \centering",
        r"  \caption{Overview of the five explicit Hadamard matrices proved in this paper. All digests are SHA-256 prefixes (12 hex characters); full digests and verification scripts are in the companion archive.}",
        r"  \label{tab:summary}",
        r"  \small",
        r"  \renewcommand{\arraystretch}{1.15}",
        r"  \begin{tabular}{@{}r l l r r l l@{}}",
        r"    \toprule",
        r"    Order $n$ & Factor & Family & $w$ & Pairs $n(n{-}1)/2$ & Constr.\ SHA & Norm.\ SHA \\",
        r"    \midrule",
    ]
    for o in metrics["orders"]:
        n = o["order"]
        p = o["p"]
        lines.append(
            f"    {n} & $4\\cdot {p}$ & {o['family']} & {o['border']} & "
            f"{fmt_int(o['pairs'])} & \\texttt{{{o['construction_sha256'][:12]}}} & "
            f"\\texttt{{{o['normalized_sha256'][:12]}}} \\\\"
        )
    lines.extend([
        r"    \bottomrule",
        r"  \end{tabular}",
        r"\end{table}",
        "",
    ])
    (TABLES_DIR / "tab_summary.tex").write_text("\n".join(lines), encoding="utf-8")

    # 2. Order 3628 certificate table
    c36 = metrics["certs"]["3628"]
    lines = [
        r"\begin{table}[tbp]",
        r"  \centering",
        r"  \caption{Compact certificate for order $3628 = 4 \cdot 907$ in the $\mathbb{F}_3^2 \times \mathbb{F}_2^2 \times \mathbb{F}_5^2$ representation. Each hex mask encodes one row LSB-first ($1 \mapsto +1$, $0 \mapsto -1$).}",
        r"  \label{tab:cert3628}",
        r"  \scriptsize",
        r"  \setlength{\tabcolsep}{4pt}",
        r"  \renewcommand{\arraystretch}{1.12}",
        r"  \begin{tabular}{@{}r l l l @{\hspace{1.2em}} r l l l@{}}",
        r"    \toprule",
        r"    \multicolumn{8}{@{}l@{}}{\textbf{252-bit core (70b $U$, 182b $V$):} \texttt{" + c36["core_hex"] + r"}} \\",
        r"    \midrule",
        r"    $r$ & $D_r$ (36b) & $E_r$ (36b) & $C_r$ (28b) & $r$ & $D_r$ (36b) & $E_r$ (36b) & $C_r$ (28b) \\",
        r"    \midrule",
    ]
    for r in range(14):
        r2 = r + 14
        lines.append(
            f"    {r} & \\texttt{{{c36['d_hex'][r]}}} & \\texttt{{{c36['e_hex'][r]}}} & \\texttt{{{c36['c_hex'][r]}}} & "
            f"{r2} & \\texttt{{{c36['d_hex'][r2]}}} & \\texttt{{{c36['e_hex'][r2]}}} & \\texttt{{{c36['c_hex'][r2]}}} \\\\"
        )
    lines.extend([
        r"    \bottomrule",
        r"  \end{tabular}",
        r"\end{table}",
        "",
    ])
    (TABLES_DIR / "tab_cert_3628.tex").write_text("\n".join(lines), encoding="utf-8")

    # 3. Order 3788 certificate table (16 x 15 integers)
    c37 = metrics["certs"]["3788"]
    col_spec = "@{}r " + "r" * 15 + "@{}"
    hdr = " & ".join(str(j) for j in range(15))
    lines = [
        r"\begin{table}[tbp]",
        r"  \centering",
        r"  \caption{Complete 16-by-15 integer certificate for order $3788 = 4 \cdot 947$ ($m = 946 = 2 \cdot 11 \cdot 43$). Columns index $0$, the seven $\langle 6\rangle$-orbits of $(1,2,3,4,5,9,10)$ mod~$43$, and their negatives. Rows $0\text{--}7$ give $\mathbb{Z}_2$-signed fibre sums $\ell$; rows $8\text{--}15$ give Legendre-symbol coefficients over $\mathbb{F}_{11}$.}",
        r"  \label{tab:cert3788}",
        r"  \scriptsize",
        r"  \setlength{\tabcolsep}{3.5pt}",
        r"  \renewcommand{\arraystretch}{1.12}",
        f"  \\begin{{tabular}}{{{col_spec}}}",
        r"    \toprule",
        f"    Row & {hdr} \\\\",
        r"    \midrule",
    ]
    for i, row in enumerate(c37):
        if i == 8:
            lines.append(r"    \midrule")
        vals = " & ".join(f"${v}$" for v in row)
        lines.append(f"    {i} & {vals} \\\\")
    lines.extend([
        r"    \bottomrule",
        r"  \end{tabular}",
        r"\end{table}",
        "",
    ])
    (TABLES_DIR / "tab_cert_3788.tex").write_text("\n".join(lines), encoding="utf-8")

    # 4. Order 4348 certificate table
    c43 = metrics["certs"]["4348"]
    lines = [
        r"\begin{table}[tbp]",
        r"  \centering",
        r"  \caption{Complete certificate for order $4348 = 4 \cdot 1087$ over $C_2^2 \times C_{271}$ ($m = 1084$). Left: the four Walsh-layer integer pairs $(a_t, b_t)$. Right: the 12 integer bitmasks (16 bits each, LSB-first) defining the border frames $D$ and $E$.}",
        r"  \label{tab:cert4348}",
        r"  \small",
        r"  \renewcommand{\arraystretch}{1.12}",
        r"  \begin{tabular}{@{}r r r @{\hspace{2.2em}} r r r @{\hspace{1.4em}} r r r@{}}",
        r"    \toprule",
        r"    $t$ & $a_t$ (54b) & $b_t$ (9b) & $r$ & $D_r$ & $E_r$ & $r$ & $D_r$ & $E_r$ \\",
        r"    \midrule",
    ]
    for i in range(6):
        left = f"{i} & {c43['rows'][i][0]} & {c43['rows'][i][1]}" if i < 4 else " & & "
        lines.append(
            f"    {left} & {i} & {c43['d_masks'][i]} & {c43['e_masks'][i]} & "
            f"{i + 6} & {c43['d_masks'][i + 6]} & {c43['e_masks'][i + 6]} \\\\"
        )
    lines.extend([
        r"    \bottomrule",
        r"  \end{tabular}",
        r"\end{table}",
        "",
    ])
    (TABLES_DIR / "tab_cert_4348.tex").write_text("\n".join(lines), encoding="utf-8")

    # 5. Order 5884 certificate table
    c58 = metrics["certs"]["5884"]
    lines = [
        r"\begin{table}[tbp]",
        r"  \centering",
        r"  \caption{All 36 hexadecimal 30-bit words (324 bytes) for order $5884 = 4 \cdot 1471$. Row $u$ forms the diagonal seed $B_0 = G(u)$; rows $v_1, \dots, v_8$ form the eight order-120 tiles for slopes $0, \dots, 6, \infty$ of $\mathrm{AG}(2, 7)$. Bit $t$ (LSB-first) is $+1$ if set and $-1$ otherwise.}",
        r"  \label{tab:cert5884}",
        r"  \small",
        r"  \renewcommand{\arraystretch}{1.12}",
        r"  \begin{tabular}{@{}l l l l l@{}}",
        r"    \toprule",
        r"    Quadruple & Word 0 & Word 1 & Word 2 & Word 3 \\",
        r"    \midrule",
    ]
    for i, row_str in enumerate(c58):
        lbl = "$u$ (seed)" if i == 0 else f"$v_{i}$ (slope {i - 1 if i < 8 else '$\\infty$'})"
        words = " & ".join(f"\\texttt{{{w}}}" for w in row_str.split())
        lines.append(f"    {lbl} & {words} \\\\")
        if i == 0:
            lines.append(r"    \midrule")
    lines.extend([
        r"    \bottomrule",
        r"  \end{tabular}",
        r"\end{table}",
        "",
    ])
    (TABLES_DIR / "tab_cert_5884.tex").write_text("\n".join(lines), encoding="utf-8")


def write_macros(metrics: dict) -> None:
    s36 = metrics["spectra"]["3628"]
    s37 = metrics["spectra"]["3788"]
    s43 = metrics["spectra"]["4348"]
    lines = [
        "% macros.tex - generated by scripts/build_metrics.py from paper/metrics.json",
        f"\\newcommand{{\\tableFiveCount}}{{{metrics['table5_count']}}} % arXiv:2610.27175v3 Table 5 count",
        f"\\newcommand{{\\mathSevenFourCount}}{{{metrics['math74_count']}}} % Math74 v78 open count < 10000",
        f"\\newcommand{{\\priorClosedCount}}{{{len(metrics['prior_closed'])}}} % prior closed order (3452)",
        f"\\newcommand{{\\newClosedCount}}{{{len(metrics['new_orders'])}}} % new orders proved here",
        f"\\newcommand{{\\totalClosedCount}}{{{len(metrics['all_closed'])}}} % total closed orders",
        f"\\newcommand{{\\remainingMathSevenFour}}{{{len(metrics['remaining_math74'])}}} % Math74 v78 remaining < 10000",
        f"\\newcommand{{\\remainingTableFive}}{{{len(metrics['remaining_table5'])}}} % Table 5 remaining < 10000",
        f"\\newcommand{{\\remainingBelowFiveK}}{{{len(metrics['remaining_below_5000'])}}} % Math74 remaining < 5000",
        f"\\newcommand{{\\smallestOpen}}{{{metrics['smallest_open']}}} % smallest remaining open order",
        f"\\newcommand{{\\smallestOpenP}}{{{metrics['smallest_open'] // 4}}} % smallestOpen / 4",
        f"\\newcommand{{\\shiftCountThirtySixA}}{{{s36['-28']}}} % 3628 shifts with ac=-28",
        f"\\newcommand{{\\shiftCountThirtySixB}}{{{s36['-4']}}} % 3628 shifts with ac=-4",
        f"\\newcommand{{\\shiftCountThirtySixC}}{{{s36['8']}}} % 3628 shifts with ac=+8",
        f"\\newcommand{{\\shiftCountThirtySeven}}{{{s37['-4']}}} % 3788 shifts with ac=-4",
        f"\\newcommand{{\\shiftCountFortyThreeA}}{{{s43['-12']}}} % 4348 shifts with ac=-12",
        f"\\newcommand{{\\shiftCountFortyThreeB}}{{{s43['4']}}} % 4348 shifts with ac=+4",
        f"\\newcommand{{\\pairsThirtySix}}{{{fmt_int(3628 * 3627 // 2)}}} % 3628 row pairs",
        f"\\newcommand{{\\pairsThirtySeven}}{{{fmt_int(3788 * 3787 // 2)}}} % 3788 row pairs",
        f"\\newcommand{{\\pairsFortyThree}}{{{fmt_int(4348 * 4347 // 2)}}} % 4348 row pairs",
        f"\\newcommand{{\\pairsFiftyEight}}{{{fmt_int(5884 * 5883 // 2)}}} % 5884 row pairs",
        f"\\newcommand{{\\pairsSixtyTwo}}{{{fmt_int(6284 * 6283 // 2)}}} % 6284 row pairs",
        f"\\newcommand{{\\signsTotal}}{{{fmt_int(sum(n*n for n in NEW_ORDERS))}}} % total sign entries across 5 matrices",
        f"\\newcommand{{\\pairsTotal}}{{{fmt_int(sum(n*(n-1)//2 for n in NEW_ORDERS))}}} % total row pairs across 5 matrices",
        "",
    ]
    (PAPER_DIR / "macros.tex").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    md_text = CONSTRUCTIONS_MD.read_text(encoding="utf-8")
    builders = load_builders(md_text)
    ns: dict = {}
    for name, code in builders.items():
        exec(code, ns)

    orders_out = []
    spectra: dict[str, dict[str, int]] = {}
    for n in NEW_ORDERS:
        raw = ns[f"build_{n}"]()
        verify_matrix(raw, n)
        c_sha = hashlib.sha256(raw).hexdigest()
        assert c_sha == EXPECTED_CONST_SHA[n], (n, c_sha, EXPECTED_CONST_SHA[n])
        gz_path = ROOT / "orders" / str(n) / f"H{n}.txt.gz"
        norm_sha = hashlib.sha256(gzip.open(gz_path, "rb").read()).hexdigest()
        meta = META[n]
        orders_out.append({
            "order": n,
            "p": n // 4,
            "m": meta["m"],
            "border": meta["border"],
            "family": meta["family"],
            "cert_desc": meta["cert_desc"],
            "pairs": n * (n - 1) // 2,
            "half": n // 2,
            "uncompressed_bytes": len(raw),
            "construction_sha256": c_sha,
            "normalized_sha256": norm_sha,
        })
        if n in (3628, 3788, 4348):
            spectra[str(n)] = compute_spectrum_from_matrix(raw, n, meta["border"], meta["m"])
        print(f"Verified {n}: const={c_sha[:12]} norm={norm_sha[:12]}")

    c62 = extract_cert_6284(builders["build_6284"])
    v62 = np.array(c62["V"], dtype=np.int64)
    energies_6284 = (v62 * v62).sum(axis=(1, 3)).tolist()
    assert np.all(np.array(energies_6284).sum(axis=0) == 256)

    all_closed = sorted(PRIOR_CLOSED + NEW_ORDERS)
    rem_m74 = [x for x in MATH74_ORDERS if x not in all_closed]
    rem_t5 = [x for x in TABLE5_ORDERS if x not in all_closed]
    rem_5k = [x for x in rem_m74 if x <= 5000]

    metrics = {
        "table5_orders": TABLE5_ORDERS,
        "table5_count": len(TABLE5_ORDERS),
        "math74_orders": MATH74_ORDERS,
        "math74_count": len(MATH74_ORDERS),
        "prior_closed": PRIOR_CLOSED,
        "new_orders": NEW_ORDERS,
        "all_closed": all_closed,
        "remaining_math74": rem_m74,
        "remaining_table5": rem_t5,
        "remaining_below_5000": rem_5k,
        "smallest_open": rem_m74[0],
        "orders": orders_out,
        "spectra": spectra,
        "energies_6284": energies_6284,
        "certs": {
            "3628": extract_cert_3628(builders["build_3628"]),
            "3788": extract_cert_3788(builders["build_3788"]),
            "4348": extract_cert_4348(builders["build_4348"]),
            "5884": extract_cert_5884(builders["build_5884"]),
        },
    }

    PAPER_DIR.mkdir(parents=True, exist_ok=True)
    (PAPER_DIR / "metrics.json").write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    write_macros(metrics)
    write_tables(metrics)
    print("Spectra:", spectra)
    print("Energies 6284:", energies_6284)
    print(f"Open tally: Math74 {len(MATH74_ORDERS)} -> {len(rem_m74)}, <5000={rem_5k}, smallest={rem_m74[0]}")


if __name__ == "__main__":
    main()
