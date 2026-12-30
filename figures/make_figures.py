"""Generate Warm Archival vector PDF and 300-dpi PNG figures from paper/metrics.json."""
from pathlib import Path
import json
import sys

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle as fs

ROOT = Path(__file__).resolve().parent.parent
METRICS_PATH = ROOT / "paper" / "metrics.json"


def _blend(c1: str, c2: str, t: float) -> tuple[float, float, float]:
    """Linear RGB blend of two hex strings (0 -> c1, 1 -> c2)."""
    a = np.array([int(c1[i : i + 2], 16) for i in (1, 3, 5)], dtype=float) / 255.0
    b = np.array([int(c2[i : i + 2], 16) for i in (1, 3, 5)], dtype=float) / 255.0
    return tuple((1.0 - t) * a + t * b)


def plot_fig1(metrics):
    fs.apply_style()
    fig = plt.figure(figsize=(6.6, 3.35))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.12], wspace=0.22)

    # Panel a: Bordered Goethals-Seidel architecture
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.set_xlim(-0.24, 1.16)
    ax_a.set_ylim(-0.32, 1.24)
    ax_a.set_aspect("equal")
    ax_a.axis("off")

    b = 0.20
    c = 1.0 - b
    s = c / 4.0

    ax_a.add_patch(mpatches.Rectangle((0, c), b, b, facecolor=fs.PALE_GOLD, edgecolor=fs.GOLD, linewidth=1.0))
    ax_a.text(b / 2, c + b / 2, r"$C$", ha="center", va="center", fontsize=8.5, fontweight="bold", color=fs.UMBER)

    ax_a.add_patch(mpatches.Rectangle((b, c), c, b, facecolor=fs.PALE_TERRA, edgecolor=fs.TERRACOTTA, linewidth=0.9))
    ax_a.text(b + c / 2, c + b / 2, r"$E P^{\mathsf{T}}$", ha="center", va="center", fontsize=8.0, color=fs.UMBER)

    ax_a.add_patch(mpatches.Rectangle((0, 0), b, c, facecolor=fs.PALE_TERRA, edgecolor=fs.TERRACOTTA, linewidth=0.9))
    ax_a.text(b / 2, c / 2, r"$P D^{\mathsf{T}}$", ha="center", va="center", fontsize=8.0, color=fs.UMBER, rotation=90)

    labels = [
        [r"$A_0$", r"$A_1 R$", r"$A_2 R$", r"$A_3 R$"],
        [r"$-A_1 R$", r"$A_0$", r"$A_3^{\mathsf{T}} R$", r"$-A_2^{\mathsf{T}} R$"],
        [r"$-A_2 R$", r"$-A_3^{\mathsf{T}} R$", r"$A_0$", r"$A_1^{\mathsf{T}} R$"],
        [r"$-A_3 R$", r"$A_2^{\mathsf{T}} R$", r"$-A_1^{\mathsf{T}} R$", r"$A_0$"],
    ]
    for r in range(4):
        for col in range(4):
            y0 = c - (r + 1) * s
            x0 = b + col * s
            fill = fs.PALE_BLUE if r == col else fs.PALE
            edge = fs.BLUE if r == col else fs.ANNO
            ax_a.add_patch(mpatches.Rectangle((x0, y0), s, s, facecolor=fill, edgecolor=edge, linewidth=0.55))
            ax_a.text(x0 + s / 2, y0 + s / 2, labels[r][col], ha="center", va="center",
                      fontsize=6.5, color=fs.INK)

    ax_a.add_patch(mpatches.Rectangle((0, 0), 1.0, 1.0, facecolor="none", edgecolor=fs.INK, linewidth=1.0))

    # Brackets
    ty = 1.035
    ax_a.plot([0, b], [ty, ty], color=fs.ANNO, linewidth=0.7)
    ax_a.plot([0, 0], [ty - 0.018, ty + 0.018], color=fs.ANNO, linewidth=0.7)
    ax_a.plot([b, b], [ty - 0.018, ty + 0.018], color=fs.ANNO, linewidth=0.7)
    ax_a.text(b / 2, ty + 0.03, r"$w$", ha="center", va="bottom", fontsize=7.6, color=fs.ANNO)

    ax_a.plot([b, 1.0], [ty, ty], color=fs.ANNO, linewidth=0.7)
    ax_a.plot([1.0, 1.0], [ty - 0.018, ty + 0.018], color=fs.ANNO, linewidth=0.7)
    ax_a.text(b + c / 2, ty + 0.03, r"$4|G|$", ha="center", va="bottom", fontsize=7.6, color=fs.ANNO)

    rx = 1.035
    ax_a.plot([rx, rx], [c - s, c], color=fs.BLUE, linewidth=0.7)
    ax_a.plot([rx - 0.018, rx + 0.018], [c - s, c - s], color=fs.BLUE, linewidth=0.7)
    ax_a.plot([rx - 0.018, rx + 0.018], [c, c], color=fs.BLUE, linewidth=0.7)
    ax_a.text(rx + 0.03, c - s / 2, r"$|G|$", ha="left", va="center", fontsize=7.5, color=fs.BLUE)

    lx = -0.045
    ax_a.plot([lx, lx], [0, c], color=fs.TERRACOTTA, linewidth=0.7)
    ax_a.plot([lx - 0.018, lx + 0.018], [0, 0], color=fs.TERRACOTTA, linewidth=0.7)
    ax_a.plot([lx - 0.018, lx + 0.018], [c, c], color=fs.TERRACOTTA, linewidth=0.7)
    ax_a.text(lx - 0.03, c / 2, r"Core $K$", ha="right", va="center", fontsize=7.5, color=fs.TERRACOTTA, rotation=90)

    # Compact parameter summary below panel a
    by_gs = {o["order"]: o for o in metrics["orders"]}
    lines_a = [
        rf"3628: $|G| = {by_gs[3628]['m']}$, $w = {by_gs[3628]['border']}$",
        rf"3788: $|G| = {by_gs[3788]['m']}$, $w = {by_gs[3788]['border']}$",
        rf"4348: $|G| = {by_gs[4348]['m']}$, $w = {by_gs[4348]['border']}$",
    ]
    ax_a.text(0.50, -0.06, "\n".join(lines_a), ha="center", va="top", fontsize=7.0,
              color=fs.ANNO, linespacing=1.45)

    ax_a.text(-0.22, 1.22, "a", fontsize=10.5, fontweight="bold", va="top", ha="left", color=fs.INK)
    ax_a.text(-0.12, 1.22, "Bordered Goethals-Seidel array", fontsize=8.4, fontweight="bold",
              va="top", ha="left", color=fs.INK)

    # Panel b: AG(2, 7) block structure + border
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_xlim(-0.22, 1.22)
    ax_b.set_ylim(-0.32, 1.24)
    ax_b.set_aspect("equal")
    ax_b.axis("off")

    bw = 0.16
    gw = 1.0 - bw
    cell = gw / 7.0

    # Grid of 7x7 points of F_7^2 arranged as block matrix row p -> block col p'
    # Color each cell (r, c) representing p = (0, r) vs p' = (x, y)? Better: show the
    # 7x7 geometric affine plane F_7^2 with the 8 lines through (0, 0), and attach border strip!
    plane_x0, plane_y0 = 0.0, bw
    # Background cells for F_7^2 lattice
    # Distinguish the 8 slopes through (0,0) with subtle warm archival colors + symbols
    slope_palette = [
        fs.TERRACOTTA, fs.BLUE, fs.MOSS, fs.GOLD,
        _blend(fs.TERRACOTTA, fs.BLUE, 0.5),
        _blend(fs.TERRACOTTA, fs.GOLD, 0.5),
        _blend(fs.BLUE, fs.MOSS, 0.5),
        fs.UMBER,
    ]
    slope_styles = ["-", "-", "-", "-", "--", "--", "--", ":"]

    for x in range(7):
        for y in range(7):
            rx = plane_x0 + x * cell
            ry = plane_y0 + y * cell
            if x == 0 and y == 0:
                fc, ec, lw = fs.PALE_GOLD, fs.GOLD, 0.9
            else:
                fc, ec, lw = fs.PALE, fs.GRID, 0.5
            ax_b.add_patch(mpatches.Rectangle((rx, ry), cell, cell, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=1))

    # Draw the 8 lines through (0, 0) in F_7^2 as short connected segments or point dots
    for s_idx in range(8):
        col = slope_palette[s_idx]
        if s_idx < 7:
            pts = [(t, (s_idx * t) % 7) for t in range(1, 7)]
        else:
            pts = [(0, t) for t in range(1, 7)]
        for (px, py) in pts:
            cx = plane_x0 + (px + 0.5) * cell
            cy = plane_y0 + (py + 0.5) * cell
            ax_b.scatter([cx], [cy], s=26, color=col, edgecolor=fs.WHITE, linewidth=0.4, zorder=4)
            # Small label for slope index in corner or subtle line connecting nearest
            lbl = str(s_idx) if s_idx < 7 else r"$\infty$"
            ax_b.text(cx, cy, lbl, ha="center", va="center", fontsize=5.1, color=fs.WHITE, fontweight="bold", zorder=5)

    # Highlight origin block B_0 / X
    ax_b.text(plane_x0 + 0.5 * cell, plane_y0 + 0.5 * cell, r"$B_0$",
              ha="center", va="center", fontsize=6.4, fontweight="bold", color=fs.UMBER, zorder=6)

    # Right border Y, bottom border Z, corner C
    ax_b.add_patch(mpatches.Rectangle((gw, plane_y0), bw, gw, facecolor=fs.PALE_TERRA, edgecolor=fs.TERRACOTTA, linewidth=0.9, zorder=2))
    ax_b.text(gw + bw / 2, plane_y0 + gw / 2, r"$Y$ (49 copies)", ha="center", va="center", fontsize=7.3, color=fs.UMBER, rotation=90)

    ax_b.add_patch(mpatches.Rectangle((plane_x0, 0.0), gw, bw, facecolor=fs.PALE_TERRA, edgecolor=fs.TERRACOTTA, linewidth=0.9, zorder=2))
    ax_b.text(plane_x0 + gw / 2, bw / 2, r"$Z$ (49 copies)", ha="center", va="center", fontsize=7.3, color=fs.UMBER)

    ax_b.add_patch(mpatches.Rectangle((gw, 0.0), bw, bw, facecolor=fs.PALE_GOLD, edgecolor=fs.GOLD, linewidth=1.0, zorder=2))
    ax_b.text(gw + bw / 2, bw / 2, r"$C$", ha="center", va="center", fontsize=8.0, fontweight="bold", color=fs.UMBER)

    ax_b.add_patch(mpatches.Rectangle((plane_x0, 0.0), 1.0, 1.0, facecolor="none", edgecolor=fs.INK, linewidth=1.0, zorder=6))

    # Top dimension brackets
    ax_b.plot([0, gw], [ty, ty], color=fs.ANNO, linewidth=0.7)
    ax_b.plot([0, 0], [ty - 0.018, ty + 0.018], color=fs.ANNO, linewidth=0.7)
    ax_b.plot([gw, gw], [ty - 0.018, ty + 0.018], color=fs.ANNO, linewidth=0.7)
    ax_b.text(gw / 2, ty + 0.03, r"$49m$", ha="center", va="bottom", fontsize=7.6, color=fs.ANNO)

    ax_b.plot([gw, 1.0], [ty, ty], color=fs.ANNO, linewidth=0.7)
    ax_b.plot([1.0, 1.0], [ty - 0.018, ty + 0.018], color=fs.ANNO, linewidth=0.7)
    ax_b.text(gw + bw / 2, ty + 0.03, r"$w$", ha="center", va="bottom", fontsize=7.6, color=fs.ANNO)

    ax_b.text(1.045, plane_y0 + gw / 2, r"$\mathbb{F}_7^2$ slopes $0..6, \infty$",
              ha="left", va="center", fontsize=7.0, color=fs.ANNO, rotation=90)

    lines_b = [
        rf"5884: $m = {by_gs[5884]['m']}$, $w = {by_gs[5884]['border']}$ (GS seed $H_{{124}}$)",
        rf"6284: $m = {by_gs[6284]['m']}$, $w = {by_gs[6284]['border']}$ (Walsh-Q seed $H_{{140}}$)",
        r"$\mathbb{R}^{49} = \mathbf{1} \oplus \bigoplus_{s=0}^{7} V_s$  ($1 + 8 \cdot 6 = 49$)",
    ]
    ax_b.text(0.50, -0.06, "\n".join(lines_b), ha="center", va="top", fontsize=7.0,
              color=fs.ANNO, linespacing=1.55)

    ax_b.text(-0.08, 1.22, "b", fontsize=10.5, fontweight="bold", va="top", ha="left", color=fs.INK)
    ax_b.text(0.02, 1.22, r"Affine-plane $\mathrm{AG}(2,7)$ block matrix", fontsize=8.4, fontweight="bold",
              va="top", ha="left", color=fs.INK)

    fs.save_fig(fig, "fig1_families")


def plot_fig2(metrics):
    fs.apply_style()
    fig = plt.figure(figsize=(6.6, 2.95))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.34)

    # Panel a: Exact nonzero-shift autocorrelation levels for 3628, 3788, 4348
    ax_a = fig.add_subplot(gs[0, 0])
    orders_gs = [3628, 3788, 4348]
    y_pos = {3628: 2.0, 3788: 1.0, 4348: 0.0}
    colors = {3628: fs.TERRACOTTA, 3788: fs.MOSS, 4348: fs.BLUE}

    ax_a.axvline(0, color=fs.ANNO, linewidth=0.75, linestyle="--", zorder=1)
    for n in orders_gs:
        spec = metrics["spectra"][str(n)]
        y = y_pos[n]
        items = sorted((int(k), v) for k, v in spec.items())
        for val, cnt in items:
            # Draw stem vertically? Horizontal lollipop per order lane
            ax_a.plot([0, val], [y, y], color=colors[n], linewidth=1.6, alpha=0.55, zorder=2)
            size = 18.0 + 18.0 * np.log10(max(cnt, 1))
            ax_a.scatter([val], [y], s=size, color=colors[n], edgecolor=fs.WHITE, linewidth=0.6, zorder=4)
            # Clean non-overlapping label placement
            if n == 3628 and val == -28:
                ax_a.text(val, y + 0.19, f"\u221228 ({cnt})", ha="center", va="bottom",
                          fontsize=6.5, color=fs.INK)
            elif n == 3628 and val == -4:
                ax_a.text(val - 0.6, y - 0.21, f"\u22124 ({cnt})", ha="right", va="top",
                          fontsize=6.5, color=fs.INK,
                          bbox=dict(facecolor=fs.WHITE, edgecolor="none", pad=0.6))
            elif n == 3628 and val == 8:
                ax_a.text(val + 1.4, y + 0.02, f"+{val} ({cnt})", ha="left", va="center",
                          fontsize=6.5, color=fs.INK)
            elif n == 3788:
                ax_a.text(val - 1.6, y + 0.02, f"\u22124 ({cnt})", ha="right", va="center",
                          fontsize=6.5, color=fs.INK)
            elif n == 4348 and val < 0:
                ax_a.text(val - 1.6, y + 0.02, f"\u221212 ({cnt})", ha="right", va="center",
                          fontsize=6.5, color=fs.INK)
            else:
                ax_a.text(val + 1.6, y + 0.02, f"+{val} ({cnt})", ha="left", va="center",
                          fontsize=6.5, color=fs.INK)

    ax_a.set_xlim(-38, 25)
    ax_a.set_ylim(-0.55, 2.65)
    ax_a.set_yticks([0.0, 1.0, 2.0])
    ax_a.set_yticklabels(["4348\n(m = 1084)", "3788\n(m = 946)", "3628\n(m = 900)"])
    ax_a.set_xticks([-28, -12, -4, 0, 4, 8])
    ax_a.set_xlabel("Four-word autocorrelation (nonzero shifts)")
    fs.despine(ax_a)
    ax_a.text(-0.26, 1.18, "a", transform=ax_a.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")
    ax_a.text(-0.17, 1.18, "Nonzero-shift spectra", transform=ax_a.transAxes, fontsize=8.4,
              fontweight="bold", va="top", ha="left")

    # Panel b: Order 6284 Walsh-quaternionic 8 x 4 energy table
    ax_b = fig.add_subplot(gs[0, 1])
    energies = np.array(metrics["energies_6284"], dtype=int)  # shape (8, 4)
    color_map = {
        24: _blend(fs.BLUE, fs.WHITE, 0.25),
        28: _blend(fs.BLUE, fs.WHITE, 0.65),
        32: fs.PALE,
        36: _blend(fs.TERRACOTTA, fs.WHITE, 0.62),
        40: _blend(fs.TERRACOTTA, fs.WHITE, 0.22),
    }
    text_color_map = {24: fs.WHITE, 28: fs.INK, 32: fs.INK, 36: fs.INK, 40: fs.WHITE}

    n_rows, n_cols = energies.shape
    for r in range(n_rows):
        for c in range(n_cols):
            val = int(energies[r, c])
            y0 = n_rows - 1 - r
            ax_b.add_patch(mpatches.Rectangle((c, y0), 1.0, 1.0,
                                              facecolor=color_map[val], edgecolor=fs.WHITE, linewidth=1.1))
            ax_b.text(c + 0.5, y0 + 0.5, str(val), ha="center", va="center",
                      fontsize=7.6, fontweight="bold" if val != 32 else "normal",
                      color=text_color_map[val])

    # Column totals directly below
    totals = energies.sum(axis=0)
    for c in range(n_cols):
        ax_b.text(c + 0.5, -0.45, str(int(totals[c])), ha="center", va="center",
                  fontsize=7.5, fontweight="bold", color=fs.INK)
    ax_b.text(-0.14, -0.45, "Sum", ha="right", va="center", fontsize=7.2, fontweight="bold", color=fs.ANNO)

    ax_b.plot([0, 4], [0, 0], color=fs.INK, linewidth=0.9)
    ax_b.set_xlim(0, 4)
    ax_b.set_ylim(-0.85, n_rows)
    ax_b.set_xticks([0.5, 1.5, 2.5, 3.5])
    ax_b.set_xticklabels(["S0", "S1", "S2", "S3"])
    ax_b.xaxis.tick_top()
    ax_b.tick_params(axis="x", length=0, pad=4)
    ax_b.set_yticks([n_rows - 0.5 - r for r in range(n_rows)])
    ax_b.set_yticklabels([f"d = {r}" if r < 7 else r"d = $\infty$" for r in range(n_rows)])
    ax_b.tick_params(axis="y", length=0, pad=4)
    for sp in ("top", "right", "bottom", "left"):
        ax_b.spines[sp].set_visible(False)

    ax_b.text(-0.26, 1.18, "b", transform=ax_b.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")
    ax_b.text(-0.17, 1.18, "Order 6284 sector energies", transform=ax_b.transAxes, fontsize=8.4,
              fontweight="bold", va="top", ha="left")

    # Compact legend under panel b
    leg_b = [
        mpatches.Patch(facecolor=color_map[24], edgecolor=fs.ANNO, linewidth=0.4, label="24 (\u22128)"),
        mpatches.Patch(facecolor=color_map[28], edgecolor=fs.ANNO, linewidth=0.4, label="28 (\u22124)"),
        mpatches.Patch(facecolor=color_map[32], edgecolor=fs.ANNO, linewidth=0.4, label="32 (0)"),
        mpatches.Patch(facecolor=color_map[36], edgecolor=fs.ANNO, linewidth=0.4, label="36 (+4)"),
        mpatches.Patch(facecolor=color_map[40], edgecolor=fs.ANNO, linewidth=0.4, label="40 (+8)"),
    ]
    ax_b.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.48, -0.02),
                ncol=5, frameon=False, fontsize=6.4, handlelength=0.9, handletextpad=0.35, columnspacing=0.7)

    fs.save_fig(fig, "fig2_spectra")


def plot_fig3(metrics):
    fs.apply_style()
    fig, ax = plt.subplots(figsize=(6.6, 2.75))

    m74 = metrics["math74_orders"]
    prior = set(metrics["prior_closed"])
    new_set = set(metrics["new_orders"])

    # Faint horizontal row lanes for 3000s..9000s (top = 3000s, bottom = 9000s)
    decades = list(range(3, 10))
    for d in decades:
        y = 9 - d
        ax.axhline(y, color=fs.GRID, linewidth=0.8, zorder=0)

    # Label offset map for clean direct annotation (dx, dy, ha, va)
    label_specs = {
        3452: (0, 0.30, "center", "bottom", fs.UMBER),
        3628: (0, -0.32, "center", "top", fs.TERRACOTTA),
        3788: (0, 0.30, "center", "bottom", fs.TERRACOTTA),
        4076: (14, 0.24, "left", "bottom", fs.BLUE),
        4348: (0, 0.30, "center", "bottom", fs.TERRACOTTA),
        4748: (0, 0.28, "center", "bottom", fs.BLUE),
        5884: (0, 0.30, "center", "bottom", fs.TERRACOTTA),
        6284: (0, 0.30, "center", "bottom", fs.TERRACOTTA),
    }

    for n in m74:
        d = n // 1000
        x = n % 1000
        y = 9 - d
        if n in prior:
            ax.scatter([x], [y], s=50, marker="D", facecolor=fs.GOLD, edgecolor=fs.UMBER, linewidth=0.8, zorder=5)
        elif n in new_set:
            ax.scatter([x], [y], s=54, marker="s", facecolor=fs.TERRACOTTA, edgecolor=fs.WHITE, linewidth=0.6, zorder=6)
        else:
            ax.scatter([x], [y], s=32, marker="o", facecolor=fs.PALE_BLUE, edgecolor=fs.BLUE, linewidth=0.85, zorder=4)

        if n in label_specs:
            dx, dy, ha, va, col = label_specs[n]
            txt = f"{n} (smallest open)" if n == metrics["smallest_open"] else str(n)
            fw = "bold" if (n in prior or n in new_set or n == metrics["smallest_open"]) else "normal"
            ax.text(x + dx, y + dy, txt, ha=ha, va=va, fontsize=6.6, color=col, fontweight=fw)

    ax.set_xlim(-25, 1025)
    ax.set_ylim(-0.6, 6.75)
    ax.set_yticks([9 - d for d in decades])
    ax.set_yticklabels([f"{d},000s" for d in decades])
    ax.set_xticks([0, 200, 400, 600, 800, 1000])
    ax.set_xlabel("Order modulo 1,000")
    ax.set_ylabel("Thousand band")
    fs.despine(ax)

    handles = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=fs.TERRACOTTA,
               markeredgecolor=fs.WHITE, markersize=6.5, label=f"New here ({len(new_set)})"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=fs.GOLD,
               markeredgecolor=fs.UMBER, markersize=6.0, label=f"Prior closed ({len(prior)})"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=fs.PALE_BLUE,
               markeredgecolor=fs.BLUE, markersize=5.8, label=f"Still open in Math74 v78 ({len(metrics['remaining_math74'])})"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.22),
              ncol=3, frameon=False, handletextpad=0.4, columnspacing=1.5)

    fs.save_fig(fig, "fig3_open_landscape")


def main():
    metrics = json.loads(METRICS_PATH.read_text(encoding="utf-8"))
    plot_fig1(metrics)
    plot_fig2(metrics)
    plot_fig3(metrics)


if __name__ == "__main__":
    main()
