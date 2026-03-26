#!/usr/bin/env python3
"""
Script 11: Manuscript Figure Compositor
=========================================
Assembles publication-quality composite figures (Figure 1–5) for Genome Medicine
submission by combining existing analysis output figures.

Usage:
    python scripts/11_compose_manuscript_figures.py

Output:
    manuscript/figures/Figure1_framework.png/.pdf
    manuscript/figures/Figure2_CLMP_survival.png/.pdf
    manuscript/figures/Figure3_AFF4_bevacizumab.png/.pdf
    manuscript/figures/Figure4_multicohort_validation.png/.pdf
    manuscript/figures/Figure5_proteomics_summary.png/.pdf
"""

import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

# ─── Paths ────────────────────────────────────────────────────────────────────
PROJECT  = Path("/media/jaeil/ff387598-88d2-44f2-b68e-cf799d26fb68/3UTR_mutations_cancers")
FIG_EXP  = PROJECT / "results" / "figures" / "expanded"
FIG_SURV = PROJECT / "results" / "figures" / "survival"
FIG_GLAS = PROJECT / "results" / "figures" / "glass"
OUT_DIR  = PROJECT / "manuscript" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

DPI_SCREEN = 150
DPI_PRINT  = 300   # Genome Medicine requires ≥300 dpi for final submission


def load_img(path):
    """Load image; return None if file does not exist."""
    p = Path(path)
    if not p.exists():
        print(f"  [WARN] Missing: {p}")
        return None
    return mpimg.imread(str(p))


def placeholder_panel(ax, title, color="#EEEEEE"):
    """Draw a labelled placeholder for a missing source image."""
    ax.set_facecolor(color)
    ax.text(0.5, 0.5, f"[{title}]", ha="center", va="center",
            fontsize=9, color="#888888", style="italic",
            transform=ax.transAxes)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_edgecolor("#CCCCCC")


def show_img(ax, img, title=None):
    """Display a loaded image in an axis."""
    if img is None:
        placeholder_panel(ax, title or "unavailable")
    else:
        ax.imshow(img)
        ax.axis("off")
    if title:
        ax.set_title(title, fontsize=9, fontweight="bold", pad=3)


def save_fig(fig, name):
    """Save figure in both PNG and PDF at print resolution."""
    for ext in ["png", "pdf"]:
        out = OUT_DIR / f"{name}.{ext}"
        fig.savefig(out, dpi=DPI_PRINT, bbox_inches="tight")
        print(f"  Saved → {out}")
    plt.close(fig)


# ─── Figure 1: De-repression Score Framework ─────────────────────────────────
def make_figure1():
    """
    3-panel + schematic figure illustrating the DS analytical framework:
      A) Schematic of 3'UTR miRNA binding disruption by somatic mutation
      B) Top candidate genes forest plot (DS rank)
      C) miRNA coverage heatmap (gene × miRNA)
      D) IDH-stratified CLMP/AFF4 expression boxplot
    """
    print("Building Figure 1: Framework...")
    fig = plt.figure(figsize=(18, 14))
    fig.suptitle("Figure 1  |  De-repression Score Framework and Glioma 3′UTR Mutation Landscape",
                 fontsize=12, fontweight="bold", y=0.99)

    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.35, wspace=0.25,
                           height_ratios=[1.1, 1.0])

    # Panel A – schematic (drawn programmatically)
    ax_a = fig.add_subplot(gs[0, 0])
    _draw_ds_schematic(ax_a)
    ax_a.set_title("A  |  3′UTR Mutation De-repression Concept", fontsize=9,
                   fontweight="bold", loc="left")

    # Panel B – forest plot top 200
    ax_b = fig.add_subplot(gs[0, 1:3])
    img_b = load_img(FIG_EXP / "forest_plot_top200.png")
    show_img(ax_b, img_b, "B  |  Top Candidate Genes by De-repression Score")

    # Panel C – miRNA coverage heatmap
    ax_c = fig.add_subplot(gs[1, 0:2])
    img_c = load_img(FIG_EXP / "mirna_coverage_heatmap.png")
    show_img(ax_c, img_c, "C  |  miRNA Coverage Heatmap (Top Genes × Top 200 miRNAs)")

    # Panel D – IDH boxplot
    ax_d = fig.add_subplot(gs[1, 2])
    img_d = load_img(FIG_EXP / "tcga_expression_IDH_boxplot.png")
    show_img(ax_d, img_d, "D  |  CLMP/AFF4 Expression by IDH Status (TCGA)")

    save_fig(fig, "Figure1_framework")


def _draw_ds_schematic(ax):
    """Draw a simple schematic of miRNA binding disruption."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")

    # Wild-type track
    ax.text(0.3, 8.5, "Wild-type 3′UTR", fontsize=8, fontweight="bold", color="#2c3e50")
    ax.add_patch(FancyBboxPatch((0.3, 7.6), 9.2, 0.6, boxstyle="round,pad=0.05",
                                 facecolor="#BDE4F4", edgecolor="#2980B9", lw=1.5))
    ax.text(5.0, 7.9, "miRNA binding site (7mer-A1)", ha="center", fontsize=7.5, color="#1a5276")
    ax.add_patch(FancyBboxPatch((3.8, 7.62), 2.4, 0.56, boxstyle="round,pad=0.02",
                                 facecolor="#2980B9", edgecolor="#1a5276", lw=1, alpha=0.5))

    # miRNA binding arrow (WT)
    ax.annotate("", xy=(5.0, 6.9), xytext=(5.0, 7.55),
                arrowprops=dict(arrowstyle="-|>", color="#27AE60", lw=2))
    ax.add_patch(FancyBboxPatch((3.5, 6.2), 3.0, 0.65, boxstyle="round,pad=0.05",
                                 facecolor="#A9DFBF", edgecolor="#1E8449", lw=1.5))
    ax.text(5.0, 6.52, "miR-138-5p / miR-34a-5p", ha="center", fontsize=7.5, color="#1E8449")
    ax.text(5.0, 5.85, "↓ mRNA suppressed", ha="center", fontsize=8, color="#1E8449",
            fontweight="bold")

    # Mutation track
    ax.text(0.3, 5.2, "Mutant 3′UTR  (T>G hotspot)", fontsize=8, fontweight="bold",
            color="#922B21")
    ax.add_patch(FancyBboxPatch((0.3, 4.3), 9.2, 0.6, boxstyle="round,pad=0.05",
                                 facecolor="#FADBD8", edgecolor="#C0392B", lw=1.5))
    ax.add_patch(FancyBboxPatch((3.8, 4.32), 2.4, 0.56, boxstyle="round,pad=0.02",
                                 facecolor="#E74C3C", edgecolor="#922B21", lw=1.5, alpha=0.7))
    ax.text(5.0, 4.6, "DISRUPTED binding site", ha="center", fontsize=7.5, color="#922B21",
            fontweight="bold")
    ax.text(5.0, 3.85, "✗  miRNA binding blocked", ha="center", fontsize=8, color="#C0392B",
            style="italic")
    ax.text(5.0, 3.35, "↑ mRNA de-repressed → protein ↑", ha="center", fontsize=8,
            color="#7D3C98", fontweight="bold")

    # DS formula
    ax.add_patch(FancyBboxPatch((0.3, 0.5), 9.2, 2.6, boxstyle="round,pad=0.1",
                                 facecolor="#FEF9E7", edgecolor="#F39C12", lw=1.5))
    ax.text(0.6, 2.85, "De-repression Score (DS)", fontsize=8.5, fontweight="bold",
            color="#784212")
    ax.text(0.6, 2.3,
            "DS = mut_rate × tier_w × site_w × |context_score| × multi_miRNA_bonus × 1000",
            fontsize=7, color="#333333", family="monospace")
    ax.text(0.6, 1.75, "Tier weights:   Tier1=1.0   Tier2=0.7   Tier3=0.4", fontsize=7,
            color="#555555")
    ax.text(0.6, 1.25, "Site weights:   8mer=1.0   7mer-m8=0.9   7mer-A1=0.8   6mer=0.5",
            fontsize=7, color="#555555")
    ax.text(0.6, 0.75,
            "multi_miRNA_bonus = 1.0 + 0.3 × log₂(n_targeting_miRNAs)   [top-200 glioma miRNAs]",
            fontsize=7, color="#555555")


# ─── Figure 2: CLMP Survival Evidence ────────────────────────────────────────
def make_figure2():
    """
    CLMP prognostic evidence:
      A) TCGA GBM KM (mutation carriers vs non-carriers)
      B) TCGA expression KM (high vs low, IDH-WT GBM)
      C) TCGA Cox forest plot
      D) Combined cohort KM
    """
    print("Building Figure 2: CLMP survival...")
    fig = plt.figure(figsize=(18, 12))
    fig.suptitle("Figure 2  |  CLMP 3′UTR Hotspot Mutation and Expression Associate with\n"
                 "Poor Prognosis in Glioblastoma",
                 fontsize=12, fontweight="bold", y=0.99)

    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.25)

    panels = [
        (gs[0, 0], FIG_EXP / "KM_CLMP_TCGA_GBM.png",
         "A  |  CLMP 3′UTR Mutation: TCGA GBM Kaplan-Meier"),
        (gs[0, 1], FIG_EXP / "tcga_CLMP_expression_KM.png",
         "B  |  CLMP Expression: TCGA Multi-cohort KM"),
        (gs[1, 0], FIG_EXP / "tcga_expression_cox_forest.png",
         "C  |  Cox Proportional Hazards (IDH-adjusted): TCGA"),
        (gs[1, 1], FIG_EXP / "KM_CLMP_combined.png",
         "D  |  CLMP 3′UTR Mutation: Combined GBM+LGG KM"),
    ]

    for spec, src, title in panels:
        ax = fig.add_subplot(spec)
        show_img(ax, load_img(src), title)

    save_fig(fig, "Figure2_CLMP_survival")


# ─── Figure 3: AFF4 Bevacizumab ───────────────────────────────────────────────
def make_figure3():
    """
    AFF4 predictive biomarker for Bevacizumab:
      A) AFF4 3'UTR mutation KM in Bevacizumab-treated patients
      B) Drug exposure comparison bar chart
      C) AFF4 expression KM (TCGA multi-panel)
      D) AFF4 combined cohort KM
    """
    print("Building Figure 3: AFF4 Bevacizumab...")
    fig = plt.figure(figsize=(18, 12))
    fig.suptitle("Figure 3  |  AFF4 3′UTR Hotspot Mutation Predicts Reduced Survival\n"
                 "in Bevacizumab-Treated Glioblastoma Patients",
                 fontsize=12, fontweight="bold", y=0.99)

    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.25)

    panels = [
        (gs[0, 0], FIG_EXP / "drug_response_KM_CLMP_AFF4.png",
         "A  |  AFF4 Mutation: Drug Response KM (Bevacizumab highlighted)"),
        (gs[0, 1], FIG_EXP / "drug_exposure_barplot_CLMP_AFF4.png",
         "B  |  Bevacizumab Exposure Rate: AFF4 Mutant vs Wild-type"),
        (gs[1, 0], FIG_EXP / "tcga_AFF4_expression_KM.png",
         "C  |  AFF4 Expression KM: TCGA Multi-cohort"),
        (gs[1, 1], FIG_EXP / "KM_AFF4_combined.png",
         "D  |  AFF4 3′UTR Mutation: Combined GBM+LGG Survival"),
    ]

    for spec, src, title in panels:
        ax = fig.add_subplot(spec)
        show_img(ax, load_img(src), title)

    save_fig(fig, "Figure3_AFF4_bevacizumab")


# ─── Figure 4: Multi-cohort Validation ───────────────────────────────────────
def make_figure4():
    """
    Independent cohort validation:
      A) CGGA + TCGA expression validation (8-panel)
      B) GLASS validation figure (6-panel KM + longitudinal + IDH)
    """
    print("Building Figure 4: Multi-cohort validation...")
    fig = plt.figure(figsize=(20, 16))
    fig.suptitle("Figure 4  |  CLMP Prognostic Association Validated in Three Independent Cohorts\n"
                 "(TCGA, CGGA, GLASS; n=2,296 total patients)",
                 fontsize=12, fontweight="bold", y=0.99)

    gs = gridspec.GridSpec(2, 1, figure=fig, hspace=0.3, height_ratios=[1.0, 1.1])

    # CGGA + TCGA validation
    ax_top = fig.add_subplot(gs[0])
    img_top = load_img(FIG_EXP / "cgga_tcga_expression_validation.png")
    show_img(ax_top, img_top,
             "A  |  CLMP/AFF4 Expression: TCGA vs CGGA Cross-cohort Validation (n=1,943)")

    # GLASS validation
    ax_bot = fig.add_subplot(gs[1])
    img_bot = load_img(FIG_GLAS / "glass_validation_difg_glass.png")
    show_img(ax_bot, img_bot,
             "B  |  GLASS Cohort Validation: Survival, Longitudinal and IDH Analysis (n=353)")

    save_fig(fig, "Figure4_multicohort_validation")


# ─── Figure 5: Proteomics and Summary ────────────────────────────────────────
def make_figure5():
    """
    CPTAC proteomics + overall survival summary:
      A) CPTAC proteomics 5-panel
      B) Any top-200 binding site mutation KM (GBM+LGG)
    """
    print("Building Figure 5: Proteomics and summary...")
    fig = plt.figure(figsize=(20, 14))
    fig.suptitle("Figure 5  |  CPTAC Proteomic Validation and Aggregate 3′UTR Mutation\n"
                 "Survival Impact",
                 fontsize=12, fontweight="bold", y=0.99)

    gs = gridspec.GridSpec(2, 1, figure=fig, hspace=0.3, height_ratios=[1.0, 0.85])

    # CPTAC proteomics
    ax_top = fig.add_subplot(gs[0])
    img_top = load_img(FIG_EXP / "cptac_proteomics_CLMP_AFF4.png")
    show_img(ax_top, img_top,
             "A  |  CPTAC-GBM Proteomics: CLMP and AFF4 Protein Expression (n=99)")

    # Any top-200 BS mutation KM
    ax_bot = fig.add_subplot(gs[1])
    img_bot = load_img(FIG_EXP / "KM_any_top200_bs_mut_combined.png")
    if img_bot is None:
        img_bot = load_img(FIG_SURV / "KM_any_binding_site_mut_combined.png")
    show_img(ax_bot, img_bot,
             "B  |  Any Top-200 miRNA Binding Site Mutation: Combined Survival Impact")

    save_fig(fig, "Figure5_proteomics_summary")


# ─── Main ─────────────────────────────────────────────────────────────────────
def main():
    print("=" * 60)
    print("Composing manuscript figures for Genome Medicine submission")
    print(f"Output directory: {OUT_DIR}")
    print("=" * 60)

    make_figure1()
    make_figure2()
    make_figure3()
    make_figure4()
    make_figure5()

    print("\n✓ All 5 manuscript figures generated.")
    print(f"  PNG + PDF in: {OUT_DIR}")
    print("\nNote: Replace placeholder panels (if any) with final artwork")
    print("before journal submission.")


if __name__ == "__main__":
    main()
