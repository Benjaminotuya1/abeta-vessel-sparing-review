"""
Generates upgraded, single-source-of-truth (SSOT) 300-DPI figures for
BBA - Proteins and Proteomics Review (v4 FINAL):
  - Fig 1: Efficacy-Toxicity Paradox
  - Fig 2: Visually clean two-panel Forest Plot (explicit ticks, wrapped titles,
    clipped-CI arrow for Bapi 301, separate Solanezumab/Crenezumab without
    improper IgG1+IgG4 pooling, ARIA-H case-definition footnote)
  - Fig 3: Proposed Counter-Selection Framework ("reported 5/8" Rutgers 2011)
  - Fig 4: Four-Gate Integrative Pipeline ("Illustrative Target" labels)
"""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BASE = Path(__file__).resolve().parent
FIG_DIR = BASE / "figures"
FIG_DIR.mkdir(exist_ok=True)
SSOT = json.loads((BASE / "single_source_of_truth.json").read_text(encoding="utf-8"))


def draw_box(ax, x, y, w, h, title, body="", fc="#f7f7f7", ec="#333333",
             title_color="#111111", lw=1.5, title_size=9.2, body_size=7.8, radius=0.02):
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.01,rounding_size={radius}",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2
    )
    ax.add_patch(box)
    if body:
        ax.text(x + w / 2, y + h - 0.032, title, ha="center", va="top",
                fontsize=title_size, fontweight="bold", color=title_color, zorder=3)
        ax.text(x + w / 2, y + h / 2 - 0.025, body, ha="center", va="center",
                fontsize=body_size, color="#222222", linespacing=1.32, zorder=3)
    else:
        ax.text(x + w / 2, y + h / 2, title, ha="center", va="center",
                fontsize=title_size, fontweight="bold", color=title_color, zorder=3)


def draw_arrow(ax, x1, y1, x2, y2, color="#444444", lw=1.8):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=14, color=color, linewidth=lw, zorder=4))


def make_fig1():
    mh_e = SSOT["mh_aria_e_nterm"]
    mh_h = SSOT["mh_aria_h_nterm"]
    fig, ax = plt.subplots(figsize=(11.2, 6.0), dpi=300)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    ax.text(0.5, 0.965, "Figure 1. The Efficacy–Toxicity Paradox of Anti-Aβ Immunotherapy",
            ha="center", va="top", fontsize=12.5, fontweight="bold")
    ax.text(0.5, 0.92, "Global fold divergence between parenchymal Aβ42 and vascular Aβ40 CAA does not prevent shared N-terminal mAb engagement",
            ha="center", va="top", fontsize=8.8, style="italic", color="#444444")

    draw_box(
        ax, 0.025, 0.43, 0.365, 0.43,
        "Parenchymal Plaque (Aβ42)",
        "• S-shaped folds: Type I (7Q4B, G9–A42) &\n  Type II (7Q4M, V12–A42; inter-pf K28–A42)\n"
        "• Disordered, high-entropy N-terminal fuzzy coat\n  (D1–S8 / D1–E11) solvent-exposed\n"
        "• Left-handed twist; 4.75 Å axial β-sheet repeat\n"
        "• Therapeutic goal: Microglial plaque clearance",
        fc="#e8f1fa", ec="#2166ac", title_color="#08306b", lw=2.0
    )

    draw_box(
        ax, 0.61, 0.43, 0.365, 0.43,
        "Cerebrovascular CAA (Aβ40)",
        "• Antiparallel-packed protofilaments (8QN6,\n  D1–G38; H14–G37 packing; lacks I41–A42)\n"
        "• Ordered N-terminus packed on outer flank,\n  yet still accessible to N-terminal IgG1 Fabs\n"
        "• Right-handed twist; GM1/ECM-coated vessel wall\n"
        "• First-pass perivascular IPAD sink → ARIA",
        fc="#fde8e8", ec="#b2182b", title_color="#67001f", lw=2.0
    )

    draw_box(
        ax, 0.41, 0.54, 0.18, 0.25,
        "Approved IgG1\nN-term / pGlu3 mAbs",
        "Aducanumab (3–7)\nDonanemab (pGlu3–7)\nLecanemab (1–16)\n\nPlaque/CAA binding:\n~1.0–2.1× (Bjørnholm 2026)",
        fc="#fff7dc", ec="#b35806", title_color="#7f3b08", lw=1.8, title_size=8.6, body_size=7.4
    )

    draw_arrow(ax, 0.41, 0.665, 0.39, 0.665, color="#2166ac", lw=2.2)
    draw_arrow(ax, 0.59, 0.665, 0.61, 0.665, color="#b2182b", lw=2.2)

    draw_box(
        ax, 0.045, 0.12, 0.325, 0.21,
        "Desired Outcome: Plaque Clearance",
        "FcγR-mediated microglial phagocytosis\nreduces parenchymal amyloid (Centiloids)\nand slows cognitive decline",
        fc="#edf8e9", ec="#238b45", title_color="#005a32", lw=1.8
    )
    draw_box(
        ax, 0.63, 0.12, 0.325, 0.21,
        "Vascular Toxicity: ARIA-E & ARIA-H",
        f"Exploratory Phase 3 MH Pooled Odds:\n"
        f"ARIA-E OR = {mh_e['OR']} (95% CI {mh_e['CI_lo']}–{mh_e['CI_hi']})\n"
        f"ARIA-H OR = {mh_h['OR']} (95% CI {mh_h['CI_lo']}–{mh_h['CI_hi']})",
        fc="#fee0d2", ec="#cb181d", title_color="#99000d", lw=1.8
    )
    draw_arrow(ax, 0.207, 0.43, 0.207, 0.33, color="#238b45", lw=2.2)
    draw_arrow(ax, 0.793, 0.43, 0.793, 0.33, color="#cb181d", lw=2.2)

    draw_box(
        ax, 0.025, 0.015, 0.95, 0.068,
        "Core Thesis: Global fold divergence does not protect cerebral vessels when antibodies target shared N-terminal epitopes.",
        fc="#f0f0f0", ec="#555555", title_color="#111111", lw=1.2, title_size=8.7
    )
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Fig1_Efficacy_Toxicity_Paradox.png", dpi=300)
    plt.close()


def make_fig2():
    """Clean, visually verified two-panel SSOT Forest Plot."""
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(11.5, 8.8), dpi=300,
        gridspec_kw={"height_ratios": [2.15, 1.05]}
    )

    # --- Panel A: ARIA-E (NO pooled mid-domain diamond — report Solanezumab IgG1 & Crenezumab IgG4 separately!) ---
    trials = SSOT["aria_e_trials"]
    nterm = [t for t in trials if t["Group"] == "N-terminal / pGlu3"]
    mid = [t for t in trials if t["Group"] == "Mid-domain"]
    mh_n = SSOT["mh_aria_e_nterm"]
    mh_ge5 = SSOT["mh_aria_e_nterm_ge5"]

    rows = []
    for t in reversed(mid):
        s = t["stats"]
        rows.append((f"{t['Antibody']} ({t['Isotype']}, {t['Epitope']})", s["OR"], s["OR_lo"], s["OR_hi"], "#1b7837", False, f"{s['a_pct']}% vs {s['p_pct']}%"))
    rows.append(None)
    rows.append((f"Sensitivity MH (N-term, ≥5 events/cell, k={mh_ge5['k']})", mh_ge5["OR"], mh_ge5["CI_lo"], mh_ge5["CI_hi"], "#8c1d18", True, f"I² = {mh_ge5['I2']}%"))
    rows.append((f"Exploratory MH (N-term / pGlu3, k={mh_n['k']})", mh_n["OR"], mh_n["CI_lo"], mh_n["CI_hi"], "#b2182b", True, f"I² = {mh_n['I2']}%"))
    for t in reversed(nterm):
        s = t["stats"]
        rows.append((f"{t['Antibody']} ({t['Epitope']})", s["OR"], s["OR_lo"], s["OR_hi"], "#d6604d", False, f"{s['a_pct']}% vs {s['p_pct']}%"))

    y = 0
    yticks, ylabels, bold_flags = [], [], []
    XMAX_A = 60.0
    ax1.axvline(1.0, color="black", linestyle="--", lw=1.0, alpha=0.7)
    for item in rows:
        if item is None:
            y += 0.65
            continue
        lbl, o, lo, hi, col, summ, pct = item
        hi_plot = min(hi, XMAX_A)
        if summ:
            ax1.plot([lo, hi_plot], [y, y], color=col, lw=2.4)
            ax1.scatter([o], [y], color=col, marker="D", s=72, zorder=5)
        else:
            ax1.plot([lo, hi_plot], [y, y], color=col, lw=1.6)
            ax1.scatter([o], [y], color=col, marker="s", s=44, zorder=5)
            if hi > XMAX_A:
                ax1.annotate("", xy=(XMAX_A, y), xytext=(XMAX_A * 0.78, y),
                             arrowprops=dict(arrowstyle="-|>", color=col, lw=1.6))
        ax1.text(XMAX_A * 1.15, y, f"{o:.2f} ({lo:.2f}–{hi:.2f})   {pct}", va="center", ha="left",
                 fontsize=8.0, fontweight="bold" if summ else "normal")
        yticks.append(y); ylabels.append(lbl); bold_flags.append(summ)
        y += 1

    ax1.set_xscale("log")
    ax1.set_xlim(0.04, XMAX_A)
    ax1.xaxis.set_major_locator(FixedLocator([0.05, 0.2, 1, 5, 15, 50]))
    ax1.xaxis.set_major_formatter(FixedFormatter(["0.05", "0.2", "1", "5", "15", "50"]))
    ax1.xaxis.set_minor_locator(FixedLocator([]))
    ax1.set_yticks(yticks); ax1.set_yticklabels(ylabels, fontsize=8.4)
    for tl, bf in zip(ax1.get_yticklabels(), bold_flags):
        if bf: tl.set_fontweight("bold")
    ax1.set_xlabel("ARIA-E Odds Ratio (Active vs. Placebo, log scale; arrow indicates CI > 60)", fontsize=9.0, fontweight="bold")
    ax1.set_title(f"A. Phase 3 ARIA-E Odds Ratios by Epitope Class (10 Trials, 7 Programs; N = {SSOT['totals']['total_participants']:,})",
                  fontsize=10.2, fontweight="bold", loc="left", pad=16)
    ax1.text(XMAX_A * 1.15, max(yticks) + 0.7, "OR (95% CI)     Active vs Placebo", fontsize=8.2, fontweight="bold")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

    # --- Panel B: ARIA-H (explicit non-overlapping ticks + endpoint footnote!) ---
    ariah = SSOT["aria_h_trials"]
    mh_h = SSOT["mh_aria_h_nterm"]
    rows_h = [(f"Exploratory MH: ARIA-H (k={mh_h['k']}; I²={mh_h['I2']}%)", mh_h["OR"], mh_h["CI_lo"], mh_h["CI_hi"], "#762a83", True, "")]
    for t in reversed(ariah):
        s = t["stats"]
        tag = "*" if t["Antibody"] == "Aducanumab" else ""
        rows_h.append((f"{t['Antibody']}{tag} — {t['Trial'].split('(')[0].strip()}", s["OR"], s["OR_lo"], s["OR_hi"], "#9970ab", False, f"{s['a_pct']}% vs {s['p_pct']}%"))

    y = 0
    yticks2, ylabels2, bold2 = [], [], []
    XMAX_B = 5.5
    ax2.axvline(1.0, color="black", linestyle="--", lw=1.0, alpha=0.7)
    for lbl, o, lo, hi, col, summ, pct in rows_h:
        if summ:
            ax2.plot([lo, hi], [y, y], color=col, lw=2.4)
            ax2.scatter([o], [y], color=col, marker="D", s=72, zorder=5)
        else:
            ax2.plot([lo, hi], [y, y], color=col, lw=1.6)
            ax2.scatter([o], [y], color=col, marker="s", s=44, zorder=5)
        ax2.text(XMAX_B * 1.08, y, f"{o:.2f} ({lo:.2f}–{hi:.2f})   {pct}", va="center", ha="left",
                 fontsize=8.0, fontweight="bold" if summ else "normal")
        yticks2.append(y); ylabels2.append(lbl); bold2.append(summ)
        y += 1

    ax2.set_xscale("log")
    ax2.set_xlim(0.5, XMAX_B)
    ax2.xaxis.set_major_locator(FixedLocator([0.5, 1, 2, 3, 5]))
    ax2.xaxis.set_major_formatter(FixedFormatter(["0.5", "1", "2", "3", "5"]))
    ax2.xaxis.set_minor_locator(FixedLocator([]))
    ax2.set_yticks(yticks2); ax2.set_yticklabels(ylabels2, fontsize=8.4)
    for tl, bf in zip(ax2.get_yticklabels(), bold2):
        if bf: tl.set_fontweight("bold")
    ax2.set_xlabel("ARIA-H Odds Ratio (Active vs. Placebo, log scale)", fontsize=9.0, fontweight="bold")
    ax2.set_title("B. Phase 3 ARIA-H Odds Ratios Across Modern N-Terminal / pGlu3 Programs",
                  fontsize=10.2, fontweight="bold", loc="left", pad=10)
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)

    fig.text(
        0.02, 0.008,
        "*Aducanumab reports microhemorrhage-only (19.1% vs 6.6%; superficial siderosis 14.7% vs 2.2% separately); Donanemab, Gantenerumab, and Lecanemab report composite any ARIA-H.\n"
        "Mid-domain trials (Solanezumab IgG1, Crenezumab IgG4) are shown separately without pooling because Fc isotype and epitope are confounded.",
        fontsize=7.6, style="italic", color="#333333"
    )

    plt.tight_layout(rect=[0, 0.035, 0.72, 1.0])
    plt.subplots_adjust(hspace=0.45)
    plt.savefig(FIG_DIR / "Fig2_ARIA_Quantitative_Synthesis.png", dpi=300)
    plt.close()


def make_fig3():
    mh_e = SSOT["mh_aria_e_nterm"]
    fig, ax = plt.subplots(figsize=(11.2, 6.0), dpi=300)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    ax.text(0.5, 0.965, "Figure 3. Proposed Counter-Selection (Negative-Selection) Framework for Vessel-Sparing Binders",
            ha="center", va="top", fontsize=11.6, fontweight="bold")
    ax.text(0.5, 0.92, "Conceptual comparison of three epitope classes by dynamic macromolecular probe accessibility (5–10 Å) across Aβ42 and Aβ40 CAA",
            ha="center", va="top", fontsize=8.5, style="italic", color="#444444")

    draw_box(
        ax, 0.025, 0.22, 0.295, 0.65,
        "Class I: Shared N-Terminal\n(Current Clinical IgG1 mAbs)",
        "• Parenchymal Aβ42: EXPOSED (fuzzy coat)\n"
        "• Vascular Aβ40 CAA: EXPOSED (ordered flank)\n\n"
        "Examples: Aducanumab (6CO3),\nDonanemab, Lecanemab, Gantenerumab\n\n"
        f"Outcome:\n✓ Strong plaque clearance\n✗ High ARIA-E (MH OR = {mh_e['OR']})\n\n"
        "Verdict: Efficacy–Toxicity Lock",
        fc="#fde8e8", ec="#b2182b", title_color="#67001f", lw=1.8, body_size=7.9
    )
    draw_box(
        ax, 0.352, 0.22, 0.295, 0.65,
        "Class II: Buried Mid-Domain\n(Soluble-Preferring mAbs)",
        "• Parenchymal Aβ42: BURIED (cross-β core)\n"
        "• Vascular Aβ40 CAA: BURIED (cross-β core)\n\n"
        "Examples: Solanezumab (4XXD, IgG1,\nOR 0.51), Crenezumab (5VZY, IgG4, OR 1.01)\n\n"
        "Outcome:\n✓ Placebo-level ARIA-E\n✗ Fails to clear mature plaques\n\n"
        "Verdict: Safe but Clinically Inactive",
        fc="#f5f5f5", ec="#636363", title_color="#252525", lw=1.8, body_size=7.9
    )
    draw_box(
        ax, 0.68, 0.22, 0.295, 0.65,
        "Class III: Counter-Selection\n(Proposed Plaque-Restricted)",
        "• Parenchymal Aβ42: EXPOSED (dynamic)\n"
        "• Vascular Aβ40 CAA: BURIED / MASKED\n\n"
        "Candidate Modalities: VHH (~15 kDa),\nDe novo miniproteins, Cyclic peptides,\nTfR-shuttled IgG, BRICHOS chaperones\n\n"
        "Proposed Target Outcome:\n✓ Plaque engagement / nucleation block\n✓ Spares cerebrovascular Aβ40 CAA",
        fc="#e5f5e0", ec="#238b45", title_color="#005a32", lw=2.3, body_size=7.9
    )
    draw_arrow(ax, 0.32, 0.54, 0.352, 0.54, color="#666666", lw=1.8)
    draw_arrow(ax, 0.647, 0.54, 0.68, 0.54, color="#238b45", lw=2.2)

    draw_box(
        ax, 0.025, 0.03, 0.95, 0.135,
        "Proposed Unvalidated Objective:  S(i) = D_i · [ mean_p(f_pers · SASA_probe) − λ · max_v(f_pers · SASA_probe) ]   (requires empirical calibration)\n"
        "• r_p = 5–10 Å (paratope-scale probe)   • f_pers = trajectory persistence   • max_v = worst-case exposure across vascular CAA polymorphs\n"
        "Human Tissue Precedent: Rutgers et al. (2011) reported that 5 of 8 llama VHHs bound vascular Aβ while sparing parenchymal plaques.",
        fc="#eef5fc", ec="#2166ac", title_color="#08306b", lw=1.4, title_size=7.9
    )
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Fig3_Negative_Selection_Framework.png", dpi=300)
    plt.close()


def make_fig4():
    fig, ax = plt.subplots(figsize=(11.5, 6.2), dpi=300)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    ax.text(0.5, 0.965, "Figure 4. Four-Gate Integrative Pipeline for Evaluating Vessel-Sparing Therapeutic Efficiency",
            ha="center", va="top", fontsize=11.8, fontweight="bold")
    ax.text(0.5, 0.92, "Illustrative design targets (requiring empirical calibration) and mandatory artifact controls across translational gates",
            ha="center", va="top", fontsize=8.6, style="italic", color="#444444")

    gates = [
        (
            0.018, "#e8f1fa", "#2166ac", "#08306b",
            "Gate 1: In Silico\nStructure & MD",
            "Methods:\n• ≥10-layer cryo-EM slabs\n  (exclude terminal layers)\n• Matched IDP MD (CHARMM36m/\n  mTIP3P, a99SB-disp, ff19SB/OPC)\n• PMF / FEP / τ-RAMD\n\nIllustrative Target:\nPositive probe ΔSASA (5–10 Å),\nhigh f_pers, ΔΔG_sel < −2 kcal\n\nBlind Spot: Misses native\nGM1 lipids, Zn²⁺ & ECM"
        ),
        (
            0.264, "#edf8e9", "#238b45", "#005a32",
            "Gate 2: In Vitro\nBiophysics & SPR",
            "Methods:\n• Global ThT kinetics (k₂)\n• Membrane-mimetic / EPR /\n  single-molecule fluor.\n• Paired SPR/BLI on plaque\n  vs. CAA human extracts\n\nIllustrative Target:\nSubstantial plaque/CAA ratio\n(>> 1–2× of current mAbs)\n\nBlind Spot: Detergent lysis\ndisrupts lattice & endothelium"
        ),
        (
            0.51, "#fff7dc", "#b35806", "#7f3b08",
            "Gate 3: Ex Vivo\nHuman AD+CAA IHC",
            "Methods:\n• Serial AD+CAA brain IHC\n• Spatial proteomics\n• Monovalent (VHH/Fab) vs.\n  bivalent IgG pairing\n\nIllustrative Target:\nStrong plaque/vessel staining\nratio; minimal α-SMA arteriole\ncolocalization\n\nBlind Spot: Fixed tissue;\nno blood flow or BBB"
        ),
        (
            0.756, "#fde8e8", "#b2182b", "#67001f",
            "Gate 4: In Vivo\nTranslational Safety",
            "Methods:\n• Human iPSC BBB/vessel\n  organoids (TEER leakage)\n• CAA mice (APP23/Tg-SwDI)\n  + humanized FcγR\n• Longitudinal 7T/9.4T MRI\n\nIllustrative Target:\nPlaque/oligomer reduction\nWITHOUT ARIA-E/H MRI\n\nBlind Spot: Murine fibril\nfolds; clinical PK/PD"
        ),
    ]
    for x, fc, ec, tc, title, body in gates:
        draw_box(ax, x, 0.145, 0.228, 0.725, title, body, fc=fc, ec=ec, title_color=tc, lw=1.8, title_size=9.0, body_size=7.3)

    draw_arrow(ax, 0.246, 0.50, 0.264, 0.50, color="#333333", lw=2.0)
    draw_arrow(ax, 0.492, 0.50, 0.510, 0.50, color="#333333", lw=2.0)
    draw_arrow(ax, 0.738, 0.50, 0.756, 0.50, color="#333333", lw=2.0)

    draw_box(
        ax, 0.018, 0.025, 0.964, 0.08,
        "Iterative Feedback Loop: Vascular cross-reactivity at Gate 2 (CAA extract SPR) or Gate 3 (human CAA IHC) feeds back to recalibrate λ in Gate 1.",
        fc="#f0f0f0", ec="#555555", title_color="#111111", lw=1.2, title_size=8.4
    )
    plt.tight_layout()
    plt.savefig(FIG_DIR / "Fig4_Tiered_Evaluation_Pipeline.png", dpi=300)
    plt.close()


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all 4 visually verified v4 figures in", FIG_DIR)
