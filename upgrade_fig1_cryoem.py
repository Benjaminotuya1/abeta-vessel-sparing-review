"""
Upgrades Figure 1 with a REAL atomic-coordinate cross-sectional cryo-EM panel
of Parenchymal Abeta42 Type I (PDB 7Q4B) vs. Leptomeningeal CAA Abeta40 Type 2 (PDB 8QN6)
directly parsed from deposited CIF coordinates, color-coded by epitope zone!
"""
import json
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BASE = Path(__file__).resolve().parent
PARENT = BASE.parent
CIFDIR = PARENT / "002_structure_curation" / "cif"
FIG_OUT = BASE / "figures" / "Fig1_Efficacy_Toxicity_Paradox.png"
SSOT = json.loads((BASE / "single_source_of_truth.json").read_text(encoding="utf-8"))


def load_cross_section(cif_name, max_chains=2):
    """Extract C-alpha backbone trace of one fibril cross-section layer (2 protofilaments)."""
    parser = MMCIFParser(QUIET=True)
    st = parser.get_structure("x", str(CIFDIR / cif_name))
    model = next(st.get_models())
    # Deduplicate chains and pick one cross-section layer (closest Z to median)
    chains = []
    seen = []
    for ch in model:
        pts, rids = [], []
        for r in ch:
            if r.id[0] != " " or "CA" not in r:
                continue
            pts.append(r["CA"].get_coord())
            rids.append(r.id[1])
        if not pts:
            continue
        pts = np.array(pts)
        cen = pts.mean(0)
        if any(np.linalg.norm(cen - s) < 1.0 for s in seen):
            continue
        seen.append(cen)
        chains.append((cen[2], pts, np.array(rids)))
    # Project onto cross-section plane (remove fibril axis PC1)
    all_pts = np.vstack([c[1] for c in chains])
    center = all_pts.mean(0)
    _, _, vt = np.linalg.svd(all_pts - center, full_matrices=False)
    # Fibril axis is the axis along which chain centroids vary most
    cens = np.array([c[1].mean(0) for c in chains])
    _, _, vt_c = np.linalg.svd(cens - cens.mean(0), full_matrices=False)
    # Pick chains in the same Z-layer (within 2.5 A of first chain's Z)
    z0 = chains[0][0]
    layer = [c for c in chains if abs(c[0] - z0) < 2.8][:max_chains]
    out = []
    for _, pts, rids in layer:
        # Use X-Y coordinates directly (cryo-EM helical axis is Z in both 7Q4B & 8QN6!)
        xy = pts[:, :2]
        out.append((xy, rids))
    # Center the layer
    mean_xy = np.vstack([x[0] for x in out]).mean(0)
    return [(xy - mean_xy, rids) for xy, rids in out]


def plot_backbone(ax, layer, title, subtitle):
    for xy, rids in layer:
        # Color segments by epitope region
        for k in range(len(xy) - 1):
            r = rids[k]
            if r <= 16:
                col = "#d73027"  # Red: N-terminal shared mAb zone (1-16)
            elif r <= 28:
                col = "#636363"  # Gray: Buried mid-domain core (17-28)
            else:
                col = "#1b7837"  # Teal/Green: C-terminal zone (29-42)
            ax.plot(xy[k:k+2, 0], xy[k:k+2, 1], color=col, lw=3.2, solid_capstyle="round", zorder=3)
        # Highlight key landmark residues (H13, K28, M35, G37/A42)
        for idx, r in enumerate(rids):
            if r in (1, 9, 13, 28, 35, 37, 38, 42):
                c = "#d73027" if r <= 16 else ("#333333" if r <= 28 else "#1b7837")
                ax.scatter(xy[idx, 0], xy[idx, 1], s=28, color=c, edgecolor="white", lw=0.6, zorder=5)
        # Annotate first protofilament only so labels stay crisp
        if xy is layer[0][0]:
            for idx, r in enumerate(rids):
                if r in (1, 9, 13, 28, 35, 38, 42):
                    lbl = {1: "D1", 9: "G9", 13: "H13", 28: "K28", 35: "M35", 38: "G38", 42: "A42"}[r]
                    ax.annotate(lbl, (xy[idx, 0], xy[idx, 1]), xytext=(4, 4),
                                textcoords="offset points", fontsize=7.5, fontweight="bold", color="#111111")
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9.8, fontweight="bold", pad=6)
    ax.set_xlabel(subtitle, fontsize=8.0, style="italic", color="#444444")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor("#cccccc")


def main():
    l_7q4b = load_cross_section("7Q4B_asm1.cif", max_chains=2)
    l_8qn6 = load_cross_section("8QN6_asm1.cif", max_chains=2)

    mh_e = SSOT["mh_aria_e_nterm"]
    mh_h = SSOT["mh_aria_h_nterm"]

    fig = plt.figure(figsize=(11.5, 7.6), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.22, wspace=0.14)

    # Top panel (spans both columns): Clinical-Structural Paradox schematic
    ax_top = fig.add_subplot(gs[0, :])
    ax_top.set_xlim(0, 1); ax_top.set_ylim(0, 1); ax_top.axis("off")
    ax_top.text(0.5, 0.98, "Figure 1. Atomic Cross-Sections and the Efficacy–Toxicity Paradox of Anti-Aβ Immunotherapy",
                ha="center", va="top", fontsize=12.0, fontweight="bold")
    ax_top.text(0.01, 0.88, "A. Clinical–Structural Paradox: Shared N-Terminal Engagement Drives Vascular ARIA",
                ha="left", va="top", fontsize=9.8, fontweight="bold", color="#102a43")

    def box(x, y, w, h, title, body, fc, ec, tc):
        ax_top.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.01,rounding_size=0.02",
                                        facecolor=fc, edgecolor=ec, lw=1.7, zorder=2))
        ax_top.text(x + w/2, y + h - 0.04, title, ha="center", va="top", fontsize=8.8, fontweight="bold", color=tc, zorder=3)
        ax_top.text(x + w/2, y + h/2 - 0.04, body, ha="center", va="center", fontsize=7.6, color="#222222", linespacing=1.3, zorder=3)

    box(0.015, 0.14, 0.34, 0.65, "Parenchymal Plaque (Aβ42)",
        "• S-shaped cryo-EM fold (7Q4B / 7Q4M)\n• Disordered N-terminal fuzzy coat (D1–S8)\n• Goal: FcγR microglial plaque clearance\n  → Slows cognitive decline",
        "#e8f1fa", "#2166ac", "#08306b")
    box(0.395, 0.25, 0.21, 0.45, "Approved IgG1 mAbs\n(N-term / pGlu3)",
        "Aducanumab (3–7)\nDonanemab (pGlu3–7)\nLecanemab (1–16)\nPlaque/CAA: ~1.0–2.1×",
        "#fff7dc", "#b35806", "#7f3b08")
    box(0.645, 0.14, 0.34, 0.65, "Cerebrovascular CAA (Aβ40)",
        f"• Antiparallel-packed fold (8QN6, D1–G38)\n• Ordered N-terminus on outer flank\n• IPAD first-pass sink → Vascular ARIA:\n  ARIA-E OR = {mh_e['OR']} | ARIA-H OR = {mh_h['OR']}",
        "#fde8e8", "#b2182b", "#67001f")

    ax_top.add_patch(FancyArrowPatch((0.395, 0.48), (0.355, 0.48), arrowstyle="-|>", mutation_scale=14, color="#2166ac", lw=2.2))
    ax_top.add_patch(FancyArrowPatch((0.605, 0.48), (0.645, 0.48), arrowstyle="-|>", mutation_scale=14, color="#b2182b", lw=2.2))

    # Bottom left & right: REAL atomic cryo-EM backbone cross-sections!
    ax_b1 = fig.add_subplot(gs[1, 0])
    plot_backbone(ax_b1, l_7q4b, "B. Parenchymal Aβ42 Type I (PDB 7Q4B)",
                  "Ordered core G9–A42 (D1–S8 fuzzy coat disordered); M35 buried")

    ax_b2 = fig.add_subplot(gs[1, 1])
    plot_backbone(ax_b2, l_8qn6, "C. Vascular CAA Aβ40 Type 2 (PDB 8QN6)",
                  "Ordered core D1–G38; N-term packed on outer flank; G38 terminal edge")

    # Color legend bar at very bottom
    fig.text(0.5, 0.012,
             "Epitope Zones (Atomic Cα Traces):   ■ Red = N-terminal shared mAb zone (D1–K16)     ■ Gray = Buried mid-domain core (L17–K28)     ■ Green = C-terminal segment (G29–A42)",
             ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#222222")

    plt.tight_layout(rect=[0, 0.035, 1, 1])
    plt.savefig(FIG_OUT, dpi=300)
    plt.close()
    print(f"Upgraded Figure 1 with REAL atomic cryo-EM cross-sections -> {FIG_OUT}")


if __name__ == "__main__":
    main()
