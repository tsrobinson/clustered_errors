#!/usr/bin/env python3
"""Generate publication-ready PNG + SVG audit figure pairs from audit/results.parquet."""
from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "audit" / "assets"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Editorial publication style
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#444444",
    "axes.linewidth": 0.8,
    "grid.color": "#E2E6EC",
    "grid.linewidth": 0.6,
    "svg.fonttype": "none",
})

PALETTE = {
    "fc": "#1B6CA8",        # Deep blue: forced-choice conjoint (K>=2)
    "rating": "#D95F02",    # Burnt orange: rating conjoint
    "fc1": "#7570B3",       # Muted purple: single-profile binary conjoint
    "nonconj": "#1B9E77",   # Teal green: non-conjoint RM
    "accent": "#C0392B",    # Crimson accent
    "neutral": "#6C7A89",   # Slate gray
    "gold": "#E6A817",      # Amber/gold
    "dark": "#222831",
}


def design_bucket(row: pd.Series) -> str:
    if row["design_family"] != "conjoint":
        return "Non-conjoint RM"
    if row["design_subtype"] == "conjoint_rating":
        return "Rating conjoint"
    if row["profiles_per_task"] == 1:
        return "Single-profile conjoint"
    return "Forced-choice conjoint (K≥2)"


def save_pair(fig: plt.Figure, stem: str) -> None:
    png_path = OUT_DIR / f"{stem}.png"
    svg_path = OUT_DIR / f"{stem}.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {png_path.relative_to(ROOT)} ({png_path.stat().st_size:,} B) and {svg_path.relative_to(ROOT)}")


def make_fig1(ok: pd.DataFrame, study: pd.DataFrame) -> None:
    """Fig 1: SE ratios by design subtype & Tier-1 finite-population q curves + q* flips."""
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0), gridspec_kw={"width_ratios": [1.10, 1.0]})

    # --- Panel A: Horizontal strip + boxplot of R_PATE/SATE (C3) by design bucket ---
    ax = axes[0]
    ok = ok.copy()
    ok["bucket"] = ok.apply(design_bucket, axis=1)
    order = [
        "Forced-choice conjoint (K≥2)",
        "Rating conjoint",
        "Single-profile conjoint",
        "Non-conjoint RM",
    ]
    colors = [PALETTE["fc"], PALETTE["rating"], PALETTE["fc1"], PALETTE["nonconj"]]

    rng = np.random.default_rng(2026)
    y_positions = np.arange(len(order))
    x_data_max = float(ok["ratio_pate_sate_c3"].max())
    x_max = max(2.98, x_data_max + 0.68)

    for i, (bkt, col) in enumerate(zip(order, colors)):
        vals = ok.loc[ok["bucket"] == bkt, "ratio_pate_sate_c3"].dropna().to_numpy()
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        ax.scatter(
            vals,
            np.full_like(vals, i, dtype=float) + jitter,
            s=14,
            alpha=0.45,
            color=col,
            edgecolors="none",
            zorder=2,
            rasterized=True,
        )
        q25, q50, q75 = np.percentile(vals, [25, 50, 75])
        ax.plot([q25, q75], [i, i], color=PALETTE["dark"], lw=3.0, zorder=4)
        ax.scatter([q50], [i], color="white", edgecolor=PALETTE["dark"], s=48, lw=1.6, zorder=5)
        ax.text(
            x_max - 0.03,
            i,
            f"med = {q50:.3f} (n={len(vals)})",
            fontsize=8.0,
            color=PALETTE["dark"],
            ha="right",
            va="center",
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.88),
            zorder=6,
        )

    ax.axvline(1.0, color="#666666", ls="--", lw=1.0, zorder=1)
    overall_med = float(ok["ratio_pate_sate_c3"].median())
    ax.axvline(overall_med, color=PALETTE["accent"], ls=":", lw=1.2, zorder=1)
    ax.text(
        overall_med + 0.03,
        3.58,
        f"Corpus median = {overall_med:.3f}",
        fontsize=8.0,
        color=PALETTE["accent"],
        fontweight="bold",
        va="top",
        ha="left",
    )

    ax.set_yticks(y_positions)
    ax.set_yticklabels(order)
    ax.set_ylim(-0.55, 3.75)
    ax.set_xlim(0.92, x_max)
    ax.set_xlabel(r"PATE-to-SATE SE Ratio  $\mathrm{SE}_{\mathrm{C2}}(q{=}0)\;/\;\mathrm{SE}_{\mathrm{C3}}(q{=}1)$")
    ax.set_title("A. Target-Population SE Ratio Across Design Families")
    ax.grid(axis="x", linestyle="-", alpha=0.6)

    # --- Panel B: Tier-1 exact-frame SE_C3(q)/SE_CR0 trajectories + corpus flip thresholds q* ---
    ax2 = axes[1]
    t1_studies = [
        ("toral2024_ajps", "Toral (2024), q=0.892", PALETTE["accent"], 2.3, "o", 60, 7),
        ("worldbank2024_apsr", "Heinzel et al. (2025), q=0.036", PALETTE["rating"], 1.8, "o", 68, 6),
        ("teele2018_apsr", "Teele et al. (2018), q=0.064", PALETTE["nonconj"], 1.7, "o", 54, 6),
        ("blair2025_ajps", "Blair et al. (2025), q=0.036", PALETTE["fc1"], 1.6, "D", 38, 8),
        ("eady2025_apsr", "Eady & Rasmussen (2025), q=0.092", PALETTE["fc"], 1.7, "s", 46, 6),
    ]
    q_grid = np.linspace(0.0, 1.0, 201)
    toral_stats = {}
    q036_anchor = None
    for sid, lbl, col, lw, mk, msz, zord in t1_studies:
        g = ok[ok["study_id"] == sid]
        # Exact C3 variance trajectory: V_C3(q) = V_base + (1 - q)*C_gap - q*max(C_sharp, 0)
        v_base = g["V_base"].to_numpy()[:, None]
        c_gap = g["C_gap"].to_numpy()[:, None]
        c_sharp_pos = np.maximum(g["C_sharp"].to_numpy(), 0.0)[:, None]
        v_cr0 = g["V_cr0"].to_numpy()[:, None]
        v_q = np.maximum(v_base + (1.0 - q_grid[None, :]) * c_gap - q_grid[None, :] * c_sharp_pos, 1e-18)
        ratios = np.sqrt(v_q / v_cr0)
        med_curve = np.median(ratios, axis=0)
        q_doc = float(g["q_documented"].iloc[0])
        med_doc = float(g["ratio_qdoc_c3_cr0"].median())
        ax2.plot(q_grid, med_curve, color=col, lw=lw, label=lbl, zorder=4)
        ax2.scatter([q_doc], [med_doc], color=col, edgecolor="white", marker=mk, s=msz, lw=1.0, zorder=zord)
        if sid == "blair2025_ajps":
            q036_anchor = (q_doc, med_doc)
        if sid == "toral2024_ajps":
            min_doc = float(g["ratio_qdoc_c3_cr0"].min())
            med_red = (1.0 - med_doc) * 100.0
            max_red = (1.0 - min_doc) * 100.0
            n_fl_toral = int(g["flip_q0_qdoc_c3_05"].sum())
            toral_stats = dict(q_doc=q_doc, med_doc=med_doc, min_doc=min_doc, med_red=med_red, max_red=max_red, n_fl=n_fl_toral, n_tot=len(g))

    # Plot Toral min marker & callout cleanly in open whitespace below/right of the orange curve
    ax2.plot(
        [toral_stats["q_doc"], toral_stats["q_doc"]],
        [toral_stats["min_doc"], toral_stats["med_doc"]],
        color=PALETTE["accent"],
        lw=1.3,
        ls="--",
        zorder=5,
    )
    ax2.scatter([toral_stats["q_doc"]], [toral_stats["min_doc"]], color=PALETTE["accent"], marker="v", s=46, zorder=7)
    ax2.annotate(
        f"Toral (2024) at q={toral_stats['q_doc']:.3f}\nmed −{toral_stats['med_red']:.1f}%, max −{toral_stats['max_red']:.1f}%\n({toral_stats['n_fl']}/{toral_stats['n_tot']} flips)",
        xy=(toral_stats["q_doc"], toral_stats["min_doc"]),
        xytext=(0.56, 0.846),
        fontsize=7.5,
        color=PALETTE["accent"],
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#E6B0AA", alpha=0.96),
        arrowprops=dict(arrowstyle="->", color=PALETTE["accent"], lw=1.1, connectionstyle="arc3,rad=0.18"),
        zorder=9,
    )

    # Explicit annotation separating overlapping q=0.036 markers (Blair & Heinzel)
    if q036_anchor is not None:
        ax2.annotate(
            "Overlapping at q≈0.036:\nBlair (0.0364, ◆) & Heinzel (0.0360, ●)",
            xy=q036_anchor,
            xytext=(0.02, 0.908),
            fontsize=7.0,
            color=PALETTE["dark"],
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CCCCCC", alpha=0.95),
            arrowprops=dict(arrowstyle="->", color="#666666", lw=0.9, connectionstyle="arc3,rad=0.15"),
            zorder=9,
        )

    # Mark corpus q*_C3 flip thresholds along the top band
    flips = ok[ok["flip_q0_q1_c3_05"] == True]["q_star_c3_05"].dropna().to_numpy()
    n_flips = len(flips)
    n_t1 = int((ok["m_source_tier"] == "author_exact_frame").sum())
    n_t1_flips = int(ok.loc[ok["m_source_tier"] == "author_exact_frame", "flip_q0_qdoc_c3_05"].sum())
    ax2.scatter(
        flips,
        np.full_like(flips, 1.010),
        marker="|",
        s=95,
        color=PALETTE["dark"],
        lw=1.4,
        zorder=7,
        label=f"{n_flips} corpus flip thresholds q* ({n_flips/len(ok)*100:.1f}%)",
    )
    ax2.text(
        0.50,
        1.017,
        f"{n_flips}/{len(ok)} contrasts flip at q* ∈ [{flips.min():.3f}, {flips.max():.2f}] ({n_t1_flips}/{n_t1} at documented q)",
        ha="center",
        va="bottom",
        fontsize=7.6,
        color=PALETTE["dark"],
    )

    ax2.axhline(1.0, color="#666666", ls="--", lw=0.9, zorder=1)
    ax2.set_xlim(-0.02, 1.03)
    ax2.set_ylim(0.835, 1.030)
    ax2.set_xlabel(r"Sampling Fraction  $q = N / M$  (PATE $q=0 \rightarrow$ SATE $q=1$)")
    ax2.set_ylabel(r"Median $\mathrm{SE}_{\mathrm{C3}}(q)\;/\;\mathrm{SE}_{\mathrm{CR0}}$")
    ax2.set_title("B. Tier-1 Exact-Frame SE Curves & Flip Thresholds")
    ax2.grid(True, linestyle="-", alpha=0.55)
    ax2.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#DDDDDD", fontsize=7.3)

    fig.tight_layout(w_pad=2.2)
    save_pair(fig, "fig1_se_ratios_and_flips")


def make_fig2(ok: pd.DataFrame, study: pd.DataFrame) -> None:
    """Fig 2: Study-level C4 BH-FDR discovery shares across 33 studies + magnitude distributions."""
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.8), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # --- Panel A: Ranked 33-study horizontal bar chart of C4 BH-FDR discovery rate ---
    ax = axes[0]
    st = study.copy()
    st["bucket"] = st.apply(design_bucket, axis=1)
    st = st.sort_values(["share_c4_bh_05", "n_c4_bh_05", "n_contrasts_ok"], ascending=[True, True, True]).reset_index(drop=True)

    color_map = {
        "Forced-choice conjoint (K≥2)": PALETTE["fc"],
        "Rating conjoint": PALETTE["rating"],
        "Single-profile conjoint": PALETTE["fc1"],
        "Non-conjoint RM": PALETTE["nonconj"],
    }
    bar_colors = [color_map[b] for b in st["bucket"]]
    y = np.arange(len(st))

    corpus_rate = float(ok["sig_c4_bh_05"].mean() * 100.0)
    n_c4_bh = int(ok["sig_c4_bh_05"].sum())
    n_st_c4 = int((study["n_c4_bh_05"] > 0).sum())

    ax.axvline(corpus_rate, color=PALETTE["accent"], ls="--", lw=1.2, zorder=2)
    ax.barh(y, st["share_c4_bh_05"] * 100.0, color=bar_colors, height=0.72, alpha=0.88, edgecolor="none", zorder=3)
    for idx, row in st.iterrows():
        pct = float(row["share_c4_bh_05"] * 100.0)
        k = int(row["n_c4_bh_05"])
        m = int(row["n_contrasts_ok"])
        # Place bar-end label inside bar when bar terminates just left of the 40.3% vertical line
        if corpus_rate - 13.0 <= pct <= corpus_rate + 1.5:
            ax.text(
                pct - 1.5,
                idx,
                f"{k}/{m}",
                va="center",
                ha="right",
                fontsize=7.2,
                color="white",
                fontweight="bold",
                zorder=6,
            )
        else:
            ax.text(
                pct + 1.4,
                idx,
                f"{k}/{m}",
                va="center",
                ha="left",
                fontsize=7.3,
                color="#333333",
                zorder=6,
            )

    ax.text(
        corpus_rate + 1.8,
        1.1,
        f"Corpus rate: {corpus_rate:.1f}%\n({n_c4_bh}/{len(ok)} contrasts;\n{n_st_c4}/{len(study)} studies ≥ 1)",
        fontsize=7.9,
        color=PALETTE["accent"],
        fontweight="bold",
        va="bottom",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#E6B0AA", alpha=0.94),
        zorder=7,
    )

    ax.set_yticks(y)
    ax.set_yticklabels(st["citation_short"], fontsize=7.6)
    ax.set_xlim(0, 114)
    ax.set_ylim(-0.7, len(st) - 0.3)
    ax.set_xlabel("Share of Contrasts Significant Under Within-Study BH-FDR (q ≤ 0.05, %)")
    ax.set_title("A. Study-Level C4 Persistent Heterogeneity Across All 33 Studies")
    ax.grid(axis="x", alpha=0.55)

    handles = [mpatches.Patch(color=c, label=lbl, alpha=0.88) for lbl, c in color_map.items()]
    ax.legend(handles=handles, loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.6)

    # --- Panel B: Stacked two-subpanel magnitude distributions ---
    gs_right = axes[1].get_subplotspec().subgridspec(2, 1, hspace=0.44)
    axes[1].remove()
    ax_b1 = fig.add_subplot(gs_right[0])
    ax_b2 = fig.add_subplot(gs_right[1])

    # B1: sigma_tau / SD(Y) for C4 BH-sig vs non-sig
    sig_sd = ok.loc[ok["sig_c4_bh_05"] == True, "ratio_sigma_outcome_sd"].dropna().to_numpy()
    ns_sd = ok.loc[ok["sig_c4_bh_05"] == False, "ratio_sigma_outcome_sd"].dropna().to_numpy()
    bins_b1 = np.linspace(0, 1.45, 30)
    ax_b1.hist(ns_sd, bins=bins_b1, color="#BDC3C7", alpha=0.75, label=f"C4 BH-null (n={len(ns_sd)}, med={np.median(ns_sd):.2f})")
    ax_b1.hist(sig_sd, bins=bins_b1, color=PALETTE["fc"], alpha=0.80, label=f"C4 BH-sig (n={len(sig_sd)}, med={np.median(sig_sd):.2f})")
    med_all_sd = float(ok["ratio_sigma_outcome_sd"].median())
    ax_b1.axvline(med_all_sd, color=PALETTE["accent"], ls="--", lw=1.2)
    ax_b1.text(med_all_sd + 0.03, ax_b1.get_ylim()[1] * 0.85, f"All median\n{med_all_sd:.2f} SD(Y)", fontsize=8.0, color=PALETTE["accent"], fontweight="bold")
    ax_b1.set_xlabel(r"Standardized Heterogeneity  $\hat{\sigma}_\tau / \mathrm{SD}(Y)$")
    ax_b1.set_ylabel("Contrasts")
    ax_b1.set_title("B1. Effect Heterogeneity Relative to Outcome SD")
    ax_b1.grid(axis="y", alpha=0.5)
    ax_b1.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.6)

    # B2: sigma_tau / |tau_hat| among q=0 significant contrasts (log10 x-axis)
    sig_q0_all = ok[ok["sig_q0_c2_05"] == True]
    sig_q0 = sig_q0_all[sig_q0_all["ratio_sigma_abs_tau"] > 0].copy()
    vals_rel = sig_q0["ratio_sigma_abs_tau"].to_numpy()
    vals_clip = np.clip(vals_rel, 0.08, 30.0)
    bins_b2 = np.logspace(np.log10(0.08), np.log10(30.0), 28)
    counts_b2, _, _ = ax_b2.hist(vals_clip, bins=bins_b2, color=PALETTE["nonconj"], alpha=0.82, edgecolor="white", lw=0.4)
    ax_b2.set_xscale("log")
    ax_b2.axvline(1.0, color="#444444", ls=":", lw=1.2)
    med_rel_sig = float(sig_q0_all["ratio_sigma_abs_tau"].median())
    share_gt1 = float((sig_q0_all["ratio_sigma_abs_tau"] >= 1.0).mean() * 100.0)
    med_rel_all = float(ok["ratio_sigma_abs_tau"].median())
    ax_b2.axvline(med_rel_sig, color=PALETTE["accent"], ls="--", lw=1.3)
    # Give vertical headroom above bar peak near x ≈ 2 so callout box never occludes bars
    ymax_b2 = float(max(counts_b2.max(), 1))
    ax_b2.set_ylim(0, ymax_b2 * 1.36)
    callout_b2 = (
        f"Median = {med_rel_sig:.2f}" + r"$\times|\hat{\tau}|$" + "\n"
        f"({share_gt1:.1f}% have " + r"$\hat{\sigma}_\tau \geq |\hat{\tau}|$)" + "\n"
        f"[All contrasts med = {med_rel_all:.2f}" + r"$\times$]"
    )
    ax_b2.text(
        0.97,
        0.95,
        callout_b2,
        transform=ax_b2.transAxes,
        ha="right",
        va="top",
        fontsize=7.6,
        color=PALETTE["accent"],
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#E6B0AA", alpha=0.95),
    )
    ax_b2.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0])
    ax_b2.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "5", "10", "25+"])
    ax_b2.set_xlabel(rf"Heterogeneity-to-Effect Ratio  $\hat{{\sigma}}_\tau / |\hat{{\tau}}|$  (q=0 Significant Contrasts, n={len(sig_q0_all)})")
    ax_b2.set_ylabel("Contrasts")
    ax_b2.set_title("B2. Heterogeneity vs. Average Treatment Effect Magnitude")
    ax_b2.grid(axis="y", alpha=0.5)

    fig.tight_layout(w_pad=2.0)
    save_pair(fig, "fig2_c4_heterogeneity_landscape")


def make_fig3(ok: pd.DataFrame, sub_df: pd.DataFrame, lme4_df: pd.DataFrame, metrics: dict) -> None:
    """Fig 3: C4 vs R lme4 benchmark (scale-normalized) + Track 2 unmodeled heterogeneity."""
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.2), gridspec_kw={"width_ratios": [1.05, 1.05]})

    # --- Panel A: Scale-normalized C4 vs lme4 scatter ---
    ax = axes[0]
    d = ok.copy()
    d["c4_norm"] = d["sigma_tau_hat"] / d["outcome_sd"]
    d["lme4_norm"] = d["lme4_sigma_tau_hat"] / d["outcome_sd"]
    d["c4_v_norm"] = d["sigma_tau_sq_hat"] / (d["outcome_sd"] ** 2)
    d["lme4_v_norm"] = (d["lme4_sigma_tau_hat"] ** 2) / (d["outcome_sd"] ** 2)

    m_both = (d["sig_c4_bh_05"] == True) & (d["lme4_sig_bh_05"] == True)
    m_c4 = (d["sig_c4_bh_05"] == True) & (d["lme4_sig_bh_05"] == False)
    m_lm = (d["sig_c4_bh_05"] == False) & (d["lme4_sig_bh_05"] == True)
    m_ne = (d["sig_c4_bh_05"] == False) & (d["lme4_sig_bh_05"] == False)

    cats = [
        (f"Both BH-sig (n={int(m_both.sum())})", m_both, PALETTE["fc"], "o", 26, 0.78),
        (f"C4 only (n={int(m_c4.sum())})", m_c4, PALETTE["rating"], "^", 28, 0.80),
        (f"lme4 only (n={int(m_lm.sum())})", m_lm, PALETTE["nonconj"], "s", 24, 0.75),
        (f"Neither (n={int(m_ne.sum())})", m_ne, "#95A5A6", "o", 18, 0.50),
    ]
    for lbl, mask, col, mk, sz, alp in cats:
        sub = d[mask]
        ax.scatter(
            sub["lme4_norm"],
            sub["c4_norm"],
            color=col,
            marker=mk,
            s=sz,
            alpha=alp,
            edgecolors="white",
            linewidths=0.3,
            label=lbl,
            rasterized=True,
        )

    xlim_hi = 1.05
    ylim_hi = 1.48
    n_clip_a = int(((d["lme4_norm"] > xlim_hi) | (d["c4_norm"] > ylim_hi)).sum())
    ax.plot([0, ylim_hi], [0, ylim_hi], color="#444444", ls="--", lw=1.0, label="45° identity line")
    ax.set_xlim(-0.04, xlim_hi)
    ax.set_ylim(-0.04, ylim_hi)
    ax.set_xlabel(r"Mixed-Effects Benchmark  $\hat{\sigma}_{\tau,\mathrm{lme4}} / \mathrm{SD}(Y)$")
    ax.set_ylabel(r"Closed-Form C4 Estimator  $\hat{\sigma}_{\tau,\mathrm{C4}} / \mathrm{SD}(Y)$")
    ax.set_title(f"A. C4 vs. R lme4 Random-Slopes Benchmark (n={len(d)})")
    ax.grid(True, alpha=0.5)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.6)

    # Dynamic summary annotation box + explicit clipping note in lower right
    lme4_all = lme4_df.iloc[0]
    norm_r = float(d["c4_norm"].corr(d["lme4_norm"], method="pearson"))
    norm_slope = float(np.polyfit(d["lme4_v_norm"].to_numpy(), d["c4_v_norm"].to_numpy(), 1)[0])
    st_lvl = metrics["study_level"]
    pkg_s = float(st_lvl["total_pkg_runtime_sec"])
    lm_s = float(st_lvl["total_lme4_runtime_sec"])
    speedup = float(st_lvl["runtime_ratio_lme4_vs_pkg"])
    note = (
        f"{lme4_all['converged_rate']*100:.0f}% convergence ({lme4_all['singular_rate']*100:.1f}% singular boundary)\n"
        f"BH-FDR agreement: {lme4_all['agree_bh_rate']*100:.1f}% (κ = {lme4_all['kappa_bh']:.2f}, McNemar p = {lme4_all['mcnemar_p_bh']:.2f})\n"
        f"Raw Spearman ρ = {lme4_all['spearman_rho_sigma']:.3f} | Norm. Pearson r = {norm_r:.3f}\n"
        f"Norm. var slope = {norm_slope:.3f} | Runtime: {pkg_s:.1f}s vs {lm_s:,.0f}s ({speedup:.0f}×)\n"
        f"Note: {n_clip_a}/{len(d)} extreme points (x > {xlim_hi:.2f}) lie outside plotted axis."
    )
    ax.text(
        0.97,
        0.04,
        note,
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.1,
        color=PALETTE["dark"],
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC", alpha=0.95),
    )

    # --- Panel B: Split right panel — Top: R2_het explained histogram; Bottom: Detection rates by author subgroup claim ---
    gs_r = axes[1].get_subplotspec().subgridspec(2, 1, height_ratios=[1.0, 1.05], hspace=0.48)
    axes[1].remove()
    ax_top = fig.add_subplot(gs_r[0])
    ax_bot = fig.add_subplot(gs_r[1])

    c4_mod_all = ok[(ok["sig_c4_bh_05"] == True) & (ok["has_mod_cols"] == True)]
    c4_mod = c4_mod_all[c4_mod_all["r2_het_explained_trunc"].notna()]
    r2_vals = c4_mod["r2_het_explained_trunc"].to_numpy() * 100.0
    r2_q25, med_r2, r2_q75 = np.percentile(r2_vals, [25, 50, 75])
    ax_top.hist(r2_vals, bins=np.linspace(0, 100, 21), color=PALETTE["fc1"], alpha=0.84, edgecolor="white", lw=0.5)
    ax_top.axvline(med_r2, color=PALETTE["accent"], ls="--", lw=1.3)
    n_resid_sig = int((c4_mod["p_val_resid_z"] < 0.05).sum())
    pct_fin = n_resid_sig / len(c4_mod) * 100.0
    pct_tot = n_resid_sig / len(c4_mod_all) * 100.0
    ax_top.text(
        med_r2 + 4.0,
        ax_top.get_ylim()[1] * 0.70,
        f"Median explained = {med_r2:.1f}%\nIQR: {r2_q25:.1f}%–{r2_q75:.1f}%\n{n_resid_sig}/{len(c4_mod)} finite ({pct_fin:.1f}%; {pct_tot:.1f}% of {len(c4_mod_all)})\nstill significant after Lin conditioning",
        fontsize=7.5,
        color=PALETTE["accent"],
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#E6B0AA", alpha=0.92),
    )
    ax_top.set_xlim(-2, 102)
    ax_top.set_xlabel(r"Share of $\hat{\sigma}_\tau^2$ Explained by Preserved Authors' Moderators ($\widehat{R}^2_{\mathrm{het}}$, %)")
    ax_top.set_ylabel("C4 BH-Sig Contrasts")
    ax_top.set_title(f"B1. Unmodeled Heterogeneity After Authors' Moderators (n={len(c4_mod)})")
    ax_top.grid(axis="y", alpha=0.5)

    # Bottom: C4 BH-FDR detection rate read dynamically from audit/subgroup_comparison.csv with clean prose labels
    sub_lookup = sub_df.set_index(["track", "group"])
    bar_row_specs = [
        ("Track1_AuthorClaim", "orig_het_detected", "Track 1: Orig. het detected", PALETTE["fc"]),
        ("Track1_AuthorClaim", "orig_het_null", "Track 1: Orig. het null", PALETTE["rating"]),
        ("Track1_AuthorClaim", "orig_het_not_tested", "Track 1: Not tested by authors", PALETTE["accent"]),
        ("Track2_PreservedModerators", "Authors' mod_* interaction significant (raw p < 0.05)", "Track 2: Author moderators p < 0.05", PALETTE["nonconj"]),
        ("Track2_PreservedModerators", "Authors' mod_* interaction null (raw p >= 0.05)", "Track 2: Author moderators p ≥ 0.05", PALETTE["gold"]),
    ]
    bar_specs = []
    for trk, grp, clean_lbl, col in bar_row_specs:
        row = sub_lookup.loc[(trk, grp)]
        rt = float(row["c4_bh_05_rate"]) * 100.0
        fr = f"{int(row['c4_bh_05_count'])}/{int(row['n_contrasts'])}"
        bar_specs.append((clean_lbl, rt, fr, col))

    labels_b = [x[0] for x in bar_specs][::-1]
    rates_b = [x[1] for x in bar_specs][::-1]
    fracs_b = [x[2] for x in bar_specs][::-1]
    cols_b = [x[3] for x in bar_specs][::-1]
    yb = np.arange(len(labels_b))
    ax_bot.barh(yb, rates_b, color=cols_b, height=0.62, alpha=0.88)
    for idx, (rt, fr) in enumerate(zip(rates_b, fracs_b)):
        ax_bot.text(rt + 1.2, idx, f"{rt:.1f}% ({fr})", va="center", ha="left", fontsize=7.7, color=PALETTE["dark"])
    ax_bot.set_yticks(yb)
    ax_bot.set_yticklabels(labels_b, fontsize=7.9)
    ax_bot.set_xlim(0, 74)
    ax_bot.set_xlabel("C4 BH-FDR Detection Rate (q ≤ 0.05, %)")
    ax_bot.set_title("B2. C4 Detection Where Authors Found Null or Did Not Test")
    ax_bot.grid(axis="x", alpha=0.5)

    fig.tight_layout(w_pad=2.2)
    save_pair(fig, "fig3_lme4_and_moderators")


def make_fig4(ok: pd.DataFrame) -> None:
    """Fig 4: LOSO stability (S1) + forced-choice cross-task vs naive (S2a) & robustness battery (S3-S7)."""
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.1), gridspec_kw={"width_ratios": [1.05, 1.05]})

    # --- Panel A: S1 Leave-one-study-out stability across all 33 drops ---
    gs_l = axes[0].get_subplotspec().subgridspec(2, 1, hspace=0.45)
    axes[0].remove()
    ax_l1 = fig.add_subplot(gs_l[0])
    ax_l2 = fig.add_subplot(gs_l[1])

    sids = sorted(ok["study_id"].unique())
    loso_rows = []
    for sid in sids:
        sub = ok[ok["study_id"] != sid]
        loso_rows.append({
            "study_id": sid,
            "c4_bh": sub["sig_c4_bh_05"].mean() * 100.0,
            "flip_c3": sub["flip_q0_q1_c3_05"].mean() * 100.0,
        })
    loso = pd.DataFrame(loso_rows)

    base_c4 = float(ok["sig_c4_bh_05"].mean() * 100.0)
    base_flip = float(ok["flip_q0_q1_c3_05"].mean() * 100.0)

    # Sort by c4_bh for clean visual sweep
    loso_c4 = loso.sort_values("c4_bh").reset_index(drop=True)
    x_idx = np.arange(len(loso_c4))
    ax_l1.axhspan(base_c4 - 10.0, base_c4 + 10.0, color="#EBF5FB", alpha=0.75, label="±10 pp escalation band")
    ax_l1.axhline(base_c4, color=PALETTE["fc"], ls="--", lw=1.2, label=f"Full corpus ({base_c4:.1f}%)")
    ax_l1.scatter(x_idx, loso_c4["c4_bh"], s=20, color=PALETTE["fc"], zorder=4)
    ax_l1.annotate(
        f"Min: {loso_c4['c4_bh'].iloc[0]:.1f}%\n(−{loso_c4['study_id'].iloc[0].split('_')[0]})",
        xy=(0, loso_c4["c4_bh"].iloc[0]),
        xytext=(3.5, base_c4 - 8.8),
        fontsize=7.4,
        color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color="#555555", lw=0.8),
    )
    ax_l1.annotate(
        f"Max: {loso_c4['c4_bh'].iloc[-1]:.1f}%\n(−{loso_c4['study_id'].iloc[-1].split('_')[0]})",
        xy=(len(loso_c4) - 1, loso_c4["c4_bh"].iloc[-1]),
        xytext=(21.5, base_c4 + 5.2),
        fontsize=7.4,
        color=PALETTE["dark"],
        arrowprops=dict(arrowstyle="->", color="#555555", lw=0.8),
    )
    ax_l1.set_ylim(base_c4 - 11.5, base_c4 + 11.5)
    ax_l1.set_xlim(-1, len(loso_c4))
    ax_l1.set_ylabel("C4 BH-FDR (%)")
    ax_l1.set_xlabel("Omitted Study (Sorted by LOSO Rate, 33 Drops)")
    ax_l1.set_title("A1. S1 Leave-One-Study-Out Stability: C4 Detection Rate")
    ax_l1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.3)
    ax_l1.grid(axis="y", alpha=0.5)

    loso_fl = loso.sort_values("flip_c3").reset_index(drop=True)
    max_shift_fl = max(abs(loso_fl["flip_c3"].min() - base_flip), abs(loso_fl["flip_c3"].max() - base_flip))
    ax_l2.axhspan(max(0, base_flip - 5.0), base_flip + 5.0, color="#FEF5E7", alpha=0.80, label="±5 pp escalation band")
    ax_l2.axhline(base_flip, color=PALETTE["rating"], ls="--", lw=1.2, label=f"Full corpus ({base_flip:.2f}%)")
    ax_l2.scatter(x_idx, loso_fl["flip_c3"], s=20, color=PALETTE["rating"], zorder=4)
    ax_l2.text(
        16,
        base_flip + 2.4,
        f"LOSO range: [{loso_fl['flip_c3'].min():.2f}%, {loso_fl['flip_c3'].max():.2f}%] (max shift {max_shift_fl:.2f} pp)",
        ha="center",
        fontsize=7.8,
        color=PALETTE["dark"],
        fontweight="bold",
    )
    ax_l2.set_ylim(0.0, 8.2)
    ax_l2.set_xlim(-1, len(loso_fl))
    ax_l2.set_ylabel("C3 Flip Rate (%)")
    ax_l2.set_xlabel("Omitted Study (Sorted by LOSO Rate, 33 Drops)")
    ax_l2.set_title("A2. S1 Leave-One-Study-Out Stability: q=0 → q=1 Flips")
    ax_l2.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=7.3)
    ax_l2.grid(axis="y", alpha=0.5)

    # --- Panel B: Right split — Top: S2a cross-task vs naive C_gap; Bottom: Rank-order concordance across S3-S7 ---
    gs_r = axes[1].get_subplotspec().subgridspec(2, 1, height_ratios=[1.18, 0.95], hspace=0.50)
    axes[1].remove()
    ax_r1 = fig.add_subplot(gs_r[0])
    ax_r2 = fig.add_subplot(gs_r[1])

    fc = ok[(ok["design_subtype"] == "conjoint_forced_choice") & (ok["profiles_per_task"] >= 2)].copy()
    x_naive = fc["C_naive"].to_numpy() * 1e4
    y_cross = fc["C_gap"].to_numpy() * 1e4
    m_conc = ((fc["C_gap"] >= 0) & (fc["C_naive"] >= 0)) | ((fc["C_gap"] < 0) & (fc["C_naive"] < 0))
    m_pos_neg = (fc["C_gap"] > 0) & (fc["C_naive"] < 0)
    m_neg_pos = (fc["C_gap"] < 0) & (fc["C_naive"] > 0)

    ax_r1.scatter(
        x_naive[m_conc],
        y_cross[m_conc],
        s=16,
        alpha=0.55,
        color=PALETTE["fc"],
        label=f"Concordant sign (n={int(m_conc.sum())})",
        rasterized=True,
    )
    ax_r1.scatter(
        x_naive[m_pos_neg],
        y_cross[m_pos_neg],
        s=30,
        alpha=0.92,
        color=PALETTE["accent"],
        marker="D",
        label=r"$C_{\mathrm{cross}} > 0$ & $C_{\mathrm{naive}} < 0$" + f" (n={int(m_pos_neg.sum())})",
        zorder=5,
    )
    ax_r1.scatter(
        x_naive[m_neg_pos],
        y_cross[m_neg_pos],
        s=28,
        alpha=0.90,
        color=PALETTE["gold"],
        edgecolor="#555555",
        linewidths=0.4,
        marker="s",
        label=r"$C_{\mathrm{cross}} < 0$ & $C_{\mathrm{naive}} > 0$" + f" (n={int(m_neg_pos.sum())})",
        zorder=5,
    )
    ax_r1.axhline(0, color="#666666", lw=0.8, ls=":")
    ax_r1.axvline(0, color="#666666", lw=0.8, ls=":")
    lo = min(np.percentile(x_naive, 2), np.percentile(y_cross, 2)) - 0.15
    hi = max(np.percentile(x_naive, 96), np.percentile(y_cross, 96)) + 0.15
    n_clip_b1 = int(((x_naive < lo) | (x_naive > hi) | (y_cross < lo) | (y_cross > hi)).sum())
    ax_r1.plot([lo, hi], [lo, hi], color="#444444", ls="--", lw=0.9)
    ax_r1.set_xlim(lo, hi)
    ax_r1.set_ylim(lo, hi)
    ax_r1.text(
        0.98,
        0.04,
        f"Note: {n_clip_b1}/{len(fc)} extreme points outside axis limits",
        transform=ax_r1.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.9,
        style="italic",
        color="#444444",
        bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor="#DDDDDD", alpha=0.90),
    )
    ax_r1.set_xlabel(r"Naive Profile-Level $\widehat{C}_{\mathrm{naive}}\;(\times 10^4)$")
    ax_r1.set_ylabel(r"Cross-Task $\widehat{C}_{\mathrm{cross}}\;(\times 10^4)$")
    ax_r1.set_title(f"B1. S2a Forced-Choice Cross-Task vs. Naive Variance Gap (n={len(fc)})")
    ax_r1.grid(True, alpha=0.5)
    ax_r1.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.9)

    # Bottom: Spearman concordance of sigma_tau_sq_hat across S3–S7 specification sensitivities
    checks = []
    for base_lbl, col in [
        ("S7: Complete-J respondents", "sigma_tau_sq_complete_j"),
        ("S3b: Round-trend detrended", "sigma_tau_sq_rt"),
        ("S3b: Round fixed effects", "sigma_tau_sq_rfe"),
        ("S6: Unweighted vs weighted", "sigma_tau_sq_unweighted"),
        ("S2a: Naive FC profile-level", "sigma_tau_sq_naive"),
        ("S3a: Non-adjacent tasks only", "sigma_tau_sq_nonadj"),
    ]:
        sub = ok[["sigma_tau_sq_hat", col]].dropna()
        rho = float(sub["sigma_tau_sq_hat"].corr(sub[col], method="spearman"))
        checks.append((f"{base_lbl} (n={len(sub)})", rho))

    labels_c = [c[0] for c in checks][::-1]
    rhos_c = [c[1] for c in checks][::-1]
    yc = np.arange(len(labels_c))
    ax_r2.barh(yc, rhos_c, color=PALETTE["nonconj"], height=0.60, alpha=0.86)
    for idx, rv in enumerate(rhos_c):
        ax_r2.text(rv + 0.015, idx, f"ρ = {rv:.3f}", va="center", ha="left", fontsize=7.8, fontweight="bold", color=PALETTE["dark"])
    ax_r2.set_yticks(yc)
    ax_r2.set_yticklabels(labels_c, fontsize=7.8)
    ax_r2.set_xlim(0.0, 1.16)
    ax_r2.axvline(1.0, color="#666666", ls=":", lw=0.9)
    ax_r2.set_xlabel(r"Spearman Rank Correlation with Primary $\hat{\sigma}_\tau^2$")
    ax_r2.set_title("B2. Specification Robustness of Persistent Heterogeneity (S2–S7)")
    ax_r2.grid(axis="x", alpha=0.5)

    fig.tight_layout(w_pad=2.2)
    save_pair(fig, "fig4_sensitivity_and_loso")


def main() -> None:
    df = pd.read_parquet(ROOT / "audit" / "results.parquet")
    ok = df[df["est_status"] == "ok"].copy()
    study = pd.read_csv(ROOT / "audit" / "study_summary.csv")
    sub_df = pd.read_csv(ROOT / "audit" / "subgroup_comparison.csv")
    lme4_df = pd.read_csv(ROOT / "audit" / "lme4_comparison.csv")
    metrics = json.loads((ROOT / "scratch" / "974825b0-ebee-462e-b680-ed582dc49101" / "audit_report_metrics.json").read_text())

    make_fig1(ok, study)
    make_fig2(ok, study)
    make_fig3(ok, sub_df, lme4_df, metrics)
    make_fig4(ok)
    print("All 4 audit figure pairs generated successfully.")


if __name__ == "__main__":
    main()
