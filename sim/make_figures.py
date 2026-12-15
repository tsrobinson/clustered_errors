#!/usr/bin/env python3
"""Generate publication-grade static figures (PNG + SVG) for A3 simulation report.

Automatically overlays empirical (N, J) IQR from data/registry.csv onto the power map
(fig1_power_map) whenever that file exists and contains numeric N and J columns.
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.lines import Line2D
import matplotlib.ticker as mticker

WORKSPACE = Path(__file__).resolve().parents[1]
RES_DIR = WORKSPACE / "sim" / "results"
OUT_DIR = WORKSPACE / "sim" / "assets"
REGISTRY_PATH = WORKSPACE / "data" / "registry.csv"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

PALETTE = {
    "hc2": "#D95F02",
    "cr0": "#7570B3",
    "c2": "#1B9E77",
    "c3": "#0B5FA5",
    "ccv": "#E7298A",
    "lme": "#C0392B",
    "naive": "#D95F02",
    "good": "#0B5FA5",
    "neutral": "#5D6D7E",
    "accent": "#2E8B57",
}


def save_pair(fig: plt.Figure, stem: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUT_DIR / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)


def load_empirical_nj_iqr() -> dict[str, float] | None:
    """Return empirical (N, J, T) quartiles if A4 has frozen data/registry.csv."""
    if not REGISTRY_PATH.exists():
        return None
    try:
        df = pd.read_csv(REGISTRY_PATH)
    except Exception:
        return None
    n_col = next((c for c in ["n_respondents", "N", "respondents", "n_resp"] if c in df.columns), None)
    j_col = next(
        (
            c
            for c in [
                "j_rounds_nominal",
                "J",
                "j_rounds_median",
                "j_tasks",
                "J_tasks",
                "n_tasks",
                "tasks",
                "rounds",
                "profiles_per_resp",
            ]
            if c in df.columns
        ),
        None,
    )
    if n_col is None or j_col is None:
        return None
    n_vals = pd.to_numeric(df[n_col], errors="coerce").dropna()
    j_vals = pd.to_numeric(df[j_col], errors="coerce").dropna()
    if len(n_vals) < 3 or len(j_vals) < 3:
        return None
    out: dict[str, float] = {
        "n_studies": int(min(len(n_vals), len(j_vals))),
        "N_q25": float(np.percentile(n_vals, 25)),
        "N_med": float(np.percentile(n_vals, 50)),
        "N_q75": float(np.percentile(n_vals, 75)),
        "J_q25": float(np.percentile(j_vals, 25)),
        "J_med": float(np.percentile(j_vals, 50)),
        "J_q75": float(np.percentile(j_vals, 75)),
    }
    t_col = next((c for c in ["n_tasks_nominal", "T", "t_tasks"] if c in df.columns), None)
    if t_col is not None:
        t_vals = pd.to_numeric(df[t_col], errors="coerce").dropna()
        if len(t_vals) >= 3:
            out["T_q25"] = float(np.percentile(t_vals, 25))
            out["T_med"] = float(np.percentile(t_vals, 50))
            out["T_q75"] = float(np.percentile(t_vals, 75))
    return out


def make_fig1_power_map() -> None:
    pm = pd.read_csv(RES_DIR / "power_map.csv")
    emp = load_empirical_nj_iqr()

    specs = [
        (0.15, 0.5, r"Small heterogeneity ($\sigma_\tau = 0.15$)"),
        (0.25, 0.5, r"Moderate heterogeneity ($\sigma_\tau = 0.25$)"),
        (0.50, 0.5, r"Large heterogeneity ($\sigma_\tau = 0.50$)"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 5.1), sharey=True)

    N_vals = sorted(pm["N"].unique())
    J_vals = sorted(pm["J"].unique())
    X, Y = np.meshgrid(np.arange(len(J_vals)), np.arange(len(N_vals)))

    im = None
    emp_idx = None
    if emp is not None:
        emp_idx = {
            "j_q25": float(np.interp(emp["J_q25"], J_vals, np.arange(len(J_vals)))),
            "j_q75": float(np.interp(emp["J_q75"], J_vals, np.arange(len(J_vals)))),
            "n_q25": float(np.interp(emp["N_q25"], N_vals, np.arange(len(N_vals)))),
            "n_q75": float(np.interp(emp["N_q75"], N_vals, np.arange(len(N_vals)))),
            "j_med": float(np.interp(emp["J_med"], J_vals, np.arange(len(J_vals)))),
            "n_med": float(np.interp(emp["N_med"], N_vals, np.arange(len(N_vals)))),
        }

    for ax, (sig, rho, title) in zip(axes, specs):
        sub = pm[(pm["sigma_tau"] == sig) & (pm["p"] == 0.5) & (pm["rho_eps"] == rho)]
        piv = sub.pivot(index="N", columns="J", values="rej_T").reindex(index=N_vals, columns=J_vals)
        Z = piv.to_numpy()
        im = ax.imshow(Z, origin="lower", aspect="auto", cmap="viridis", vmin=0.0, vmax=1.0)

        for yi in range(len(N_vals)):
            for xi in range(len(J_vals)):
                val = Z[yi, xi]
                txt_col = "white" if val < 0.58 else "black"
                y_txt = float(yi)
                if emp_idx is not None and abs(xi - emp_idx["j_med"]) < 0.35 and abs(yi - emp_idx["n_med"]) < 0.35:
                    # Keep the star at its exact empirical coordinate and nudge the cell label within its cell
                    y_txt = float(yi) + (0.31 if emp_idx["n_med"] <= yi else -0.31)
                ax.text(xi, y_txt, f"{val:.2f}", ha="center", va="center", fontsize=7.6, color=txt_col, zorder=5)

        ax.contour(X, Y, Z, levels=[0.50, 0.80], colors=["#FF6B6B", "#FFFFFF"], linewidths=[1.8, 2.0], linestyles=["--", "-"], zorder=4)

        if emp_idx is not None:
            j_idx_q25 = emp_idx["j_q25"]
            j_idx_q75 = emp_idx["j_q75"]
            n_idx_q25 = emp_idx["n_q25"]
            n_idx_q75 = emp_idx["n_q75"]
            j_idx_med = emp_idx["j_med"]
            n_idx_med = emp_idx["n_med"]
            rect_w = max(j_idx_q75 - j_idx_q25, 0.08)
            rect_h = max(n_idx_q75 - n_idx_q25, 0.08)
            # Black outer casing ensures crisp gold contrast even on bright yellow (>=0.95) viridis cells
            rect_bg = patches.Rectangle(
                (j_idx_q25, n_idx_q25),
                rect_w,
                rect_h,
                linewidth=3.8, edgecolor="#111111", facecolor="none", linestyle="-", zorder=6,
            )
            rect_fg = patches.Rectangle(
                (j_idx_q25, n_idx_q25),
                rect_w,
                rect_h,
                linewidth=2.1, edgecolor="#FFD700", facecolor="none", linestyle="-", zorder=6.5,
            )
            ax.add_patch(rect_bg)
            ax.add_patch(rect_fg)
            ax.plot(
                j_idx_med,
                n_idx_med,
                marker="*",
                markersize=10.5,
                color="#FFD700",
                markeredgecolor="#111111",
                markeredgewidth=0.95,
                zorder=7,
            )

        ax.set_xticks(np.arange(len(J_vals)))
        ax.set_xticklabels([str(j) for j in J_vals])
        ax.set_yticks(np.arange(len(N_vals)))
        ax.set_yticklabels([str(n) for n in N_vals])
        ax.set_xlabel("Rounds per respondent ($J$)")
        ax.set_title(title, pad=8)

    axes[0].set_ylabel("Respondents ($N$)")
    fig.subplots_adjust(top=0.80, bottom=0.16, right=0.90, wspace=0.12)
    cbar_ax = fig.add_axes([0.92, 0.16, 0.018, 0.64])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label(r"Rejection rate (one-sided test $T$, $\alpha = 0.05$)")

    legend_elems = [
        Line2D([0], [0], color="#FF6B6B", lw=1.8, ls="--", label="50% power contour"),
        Line2D([0], [0], color="#444444", lw=2.0, ls="-", label="80% power contour (white on heatmap)"),
    ]
    if emp is not None:
        legend_elems.append(
            patches.Patch(
                edgecolor="#D4AF00",
                facecolor="none",
                lw=2.2,
                label=f"Empirical (N, J) IQR (n={emp['n_studies']})",
            )
        )
        legend_elems.append(
            Line2D(
                [0],
                [0],
                marker="*",
                color="none",
                markerfacecolor="#FFD700",
                markeredgecolor="#111111",
                markeredgewidth=0.9,
                markersize=10,
                label="Empirical (N, J) median",
            )
        )
    fig.legend(handles=legend_elems, loc="upper center", bbox_to_anchor=(0.48, 0.935), ncol=len(legend_elems), frameon=True)

    if emp is not None:
        t_part = (
            f"; independent tasks $T$ median {emp['T_med']:.1f} IQR [{emp['T_q25']:.1f}, {emp['T_q75']:.1f}]"
            if "T_med" in emp
            else ""
        )
        subtitle = (
            f"Baseline: $p = 0.5$, $\\rho_\\varepsilon = 0.5$, 5,000 reps/cell. "
            f"Empirical archive ($n={emp['n_studies']}$): $N$ median {emp['N_med']:,.1f} IQR [{emp['N_q25']:,.1f}, {emp['N_q75']:,.1f}], "
            f"$J$ median {emp['J_med']:.1f} IQR [{emp['J_q25']:.1f}, {emp['J_q75']:.1f}]{t_part}."
        )
    else:
        subtitle = r"Baseline design: $p = 0.5$, $\rho_\varepsilon = 0.5$, 5,000 reps/cell. Empirical $(N, J)$ IQR overlay auto-activates once data/registry.csv is frozen."
    fig.suptitle(r"Power Map of Heterogeneity Test $T$ Across $(N, J)$ and $\sigma_\tau$", fontsize=13, fontweight="bold", y=1.01)
    fig.text(0.48, 0.02, subtitle, ha="center", fontsize=8.6, color="#333333")
    save_pair(fig, "fig1_power_map")


def make_fig2_coverage_vs_q() -> None:
    bm = pd.read_csv(RES_DIR / "benchmarks_ccv_boot.csv")
    ccv = bm[bm["benchmark"] == "abadie_ccv"].copy()

    panels = [
        (5, 0.5, r"$J = 5,\ \sigma_\tau = 0.5$"),
        (10, 0.5, r"$J = 10,\ \sigma_\tau = 0.5$"),
        (10, 1.0, r"$J = 10,\ \sigma_\tau = 1.0$"),
        (20, 1.0, r"$J = 20,\ \sigma_\tau = 1.0$"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0), sharex=True, sharey=False)
    axes_flat = axes.ravel()

    series = [
        ("cov_hc2", "HC2 (unclustered)", PALETTE["hc2"], "o", "--"),
        ("cov_cr0", "CR0 (respondent-clustered)", PALETTE["cr0"], "s", "-."),
        ("cov_comp", "Abadie et al. (2022) CCV", PALETTE["ccv"], "D", ":"),
        ("cov_c2", r"$V_{\mathrm{C2}}(q)$ (conservative)", PALETTE["c2"], "^", "-"),
        ("cov_c3", r"$V_{\mathrm{C3}}(q)$ (sharp)", PALETTE["c3"], "v", "-"),
    ]

    for ax, (J, sig, title) in zip(axes_flat, panels):
        sub = ccv[(ccv["J"] == J) & (ccv["sigma_tau"] == sig)].sort_values("q")
        q = sub["q"].to_numpy()
        ax.axhline(0.95, color="black", linestyle="-", linewidth=1.0, alpha=0.65, label="Nominal 0.95" if ax is axes_flat[0] else None)
        ax.axhspan(0.95 - 3 * 0.0031, 0.95 + 3 * 0.0031, color="#CCCCCC", alpha=0.25, label=r"$\pm 3\,\mathrm{MCSE}$ band" if ax is axes_flat[0] else None)
        for col, lbl, color, mk, ls in series:
            ax.plot(q, sub[col].to_numpy(), marker=mk, linestyle=ls, linewidth=2.0, markersize=5.5, color=color, label=lbl if ax is axes_flat[0] else None)
        ymin = min(0.88, float(sub["cov_hc2"].min()) - 0.03)
        ax.set_ylim(ymin, 1.008)
        ax.set_xlim(-0.04, 1.04)
        ax.set_xticks([0.0, 0.25, 0.5, 1.0])
        ax.set_xticklabels(["0\n(PATE)", "0.25", "0.50", "1.0\n(SATE)"])
        ax.set_title(title)
        ax.grid(True, axis="y", alpha=0.25)

    axes_flat[0].set_ylabel("95% CI Empirical Coverage")
    axes_flat[2].set_ylabel("95% CI Empirical Coverage")
    axes_flat[2].set_xlabel(r"Sampling fraction $q = N/M$")
    axes_flat[3].set_xlabel(r"Sampling fraction $q = N/M$")

    handles, labels = axes_flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=4, frameon=True)
    fig.suptitle(r"Coverage Across Sampling Fraction $q$: Proposed $V_{\mathrm{C2}}, V_{\mathrm{C3}}$ vs. HC2, CR0, and Abadie CCV ($N=500, p=0.5$)",
                 fontsize=12.5, fontweight="bold", y=1.04)
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    save_pair(fig, "fig2_coverage_vs_q")


def make_fig3_conjoint() -> None:
    cj = pd.read_csv(RES_DIR / "conjoint_grid.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.0))

    # Panel A: Forced-choice Prop. 6(a) null rejection rate
    fc_scens = [
        ("fc_const_binary_K2_T5", "Binary\n$K=2$"),
        ("fc_const_binary_K3_T5", "Binary\n$K=3$"),
        ("fc_const_continuous_K2_T5", "Continuous\n$K=2$"),
        ("fc_const_continuous_K3_T5", "Continuous\n$K=3$"),
    ]
    x = np.arange(len(fc_scens))
    w = 0.36
    naive_rej, cross_rej = [], []
    for sc, _ in fc_scens:
        sub = cj[(cj["scenario"] == sc) & (cj["q"] == 0.0)]
        naive_rej.append(float(sub[sub["method"] == "naive_profile"]["rej_T"].iloc[0]))
        cross_rej.append(float(sub[sub["method"] == "cross_task"]["rej_T"].iloc[0]))

    b1 = ax1.bar(x - w / 2, naive_rej, width=w, color=PALETTE["naive"], label=r"Naive profile-level $C$")
    b2 = ax1.bar(x + w / 2, cross_rej, width=w, color=PALETTE["good"], label=r"Cross-task $C_{\mathrm{cross}}$ (Prop. 6)")
    ax1.axhline(0.05, color="black", linestyle="--", linewidth=1.1, label=r"Nominal size ($\alpha=0.05$)")
    for bars in [b1, b2]:
        for bar in bars:
            h = bar.get_height()
            y_pos = h + 0.025 if h > 0.1 else h + 0.028
            ax1.text(
                bar.get_x() + bar.get_width() / 2, y_pos, f"{h:.3f}",
                ha="center", va="bottom", fontsize=8.3,
                bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=0.6),
            )
    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl in fc_scens])
    ax1.set_ylim(0.0, 1.14)
    ax1.set_ylabel(r"Type I error rate under $\sigma_\tau^2 = 0$")
    ax1.set_title(r"(a) Forced-Choice Zero-Sum Bias (Prop. 6a, $\tau=0.24, T=5$)")
    ax1.legend(loc="upper left", frameon=True)
    ax1.grid(True, axis="y", alpha=0.25)

    # Panel B: Restricted conjoint with prohibited combinations (Prop. 5b)
    rp = cj[cj["scenario"] == "restricted_prohibited"].copy()
    qs = [0.0, 0.5, 1.0]
    x2 = np.arange(len(qs))
    n_cov = [float(rp[(rp["method"] == "naive_ols") & (rp["q"] == q)]["cov_c3"].iloc[0]) for q in qs]
    s_cov = [float(rp[(rp["method"] == "stratum_combined") & (rp["q"] == q)]["cov_c3"].iloc[0]) for q in qs]
    n_bias = float(rp[(rp["method"] == "naive_ols") & (rp["q"] == 0.0)]["beta_bias"].iloc[0])
    s_bias = float(rp[(rp["method"] == "stratum_combined") & (rp["q"] == 0.0)]["beta_bias"].iloc[0])

    b3 = ax2.bar(x2 - w / 2, n_cov, width=w, color=PALETTE["naive"], label=f"Naive OLS (bias = {n_bias:+.3f})")
    b4 = ax2.bar(x2 + w / 2, s_cov, width=w, color=PALETTE["good"], label=f"Stratum-combined Prop. 5b (bias = {s_bias:+.4f})")
    ax2.axhline(0.95, color="black", linestyle="--", linewidth=1.1, label="Nominal 0.95")
    for bars in [b3, b4]:
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2, h + 0.02, f"{h:.3f}", ha="center", va="bottom", fontsize=8.5)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(["$q=0$\n(PATE)", "$q=0.5$", "$q=1$\n(SATE)"])
    ax2.set_ylim(0.0, 1.24)
    ax2.set_ylabel(r"95% CI Empirical Coverage ($V_{\mathrm{C3}}$)")
    ax2.set_title("(b) Restricted Conjoint with Prohibited Combinations (Prop. 5b)")
    ax2.legend(loc="upper center", frameon=True, fontsize=8.3)
    ax2.grid(True, axis="y", alpha=0.25)

    fig.suptitle("Conjoint Design Extensions: Forced-Choice Cross-Task Covariance & Prohibited-Combination Stratification",
                 fontsize=12.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_pair(fig, "fig3_conjoint_forced_choice_restricted")


def make_fig4_stress_tests() -> None:
    st = pd.read_csv(RES_DIR / "stress_tests.csv")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.4, 5.0))

    # Panel A: Carryover (Prop. 11)
    co = st[st["stress_group"] == "carryover"].copy()
    co_order = [
        ("carryover_add_hom_p0.5", "Add.\nhom."),
        ("carryover_add_het_p0.5", "Add.\nhet."),
        ("carryover_inter_hom_d0_p0.5", "Inter.\nhom."),
        ("carryover_inter_het_uncorr_d0_p0.5", "Inter. het.\n(uncorr)"),
        ("carryover_inter_het_corr_d0_p0.5", "Inter. het.\n(corr)"),
        ("carryover_inter_het_stat_p0.5", "Inter. het.\n(stat)"),
    ]
    x = np.arange(len(co_order))
    diag_rej = [float(co[co["scenario"] == s]["diag_rej_rate"].iloc[0]) for s, _ in co_order]
    emp_sig = [float(co[co["scenario"] == s]["mean_est"].iloc[0]) for s, _ in co_order]
    th_sig = [float(co[co["scenario"] == s]["true_target"].iloc[0]) for s, _ in co_order]

    w = 0.36
    ax1.bar(x - w / 2, emp_sig, width=w, color=PALETTE["good"], label=r"Empirical $\mathbb{E}[\hat{\sigma}_\tau^2]$")
    ax1.bar(x + w / 2, th_sig, width=w, color="#85C1E9", edgecolor=PALETTE["good"], hatch="//", label="Prop. 11 theory")
    ax1_r = ax1.twinx()
    ax1_r.plot(x, diag_rej, color=PALETTE["lme"], marker="o", linewidth=2.0, markersize=6, label=r"$T_{\mathrm{carry}}$ power (right)")
    ax1_r.axhline(0.05, color=PALETTE["lme"], linestyle=":", linewidth=1.0, alpha=0.7)
    ax1_r.set_ylim(0, 1.08)
    ax1_r.set_ylabel(r"$T_{\mathrm{carry}}$ rejection rate", color=PALETTE["lme"])
    ax1_r.tick_params(axis="y", labelcolor=PALETTE["lme"])
    ax1_r.spines["top"].set_visible(False)
    ax1.set_xticks(x)
    ax1.set_xticklabels([l for _, l in co_order], fontsize=8)
    ax1.set_ylim(-0.05, 0.60)
    ax1.set_ylabel(r"Pooled $\hat{\sigma}_\tau^2$ vs. Prop. 11 limit")
    ax1.set_title(r"(a) Carryover Limit & Diagnostic $T_{\mathrm{carry}}$")
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1_r.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.6, frameon=True)
    ax1.grid(True, axis="y", alpha=0.25)

    # Panel B: Round-varying fatigue effects (Prop. 7) - move legend to upper left!
    rf = st[st["scenario"] == "round_round_varying_delta_sig0.5"].copy()
    rf0 = st[st["scenario"] == "round_round_varying_delta_sig0.0"].copy()
    ests = ["pooled", "rfe", "rt"]
    elbls = ["Pooled", "Round FE\n(RFE)", "Round × D\n(RT)"]
    x2 = np.arange(len(ests))
    bias0 = [float(rf0[rf0["estimator"] == e]["mean_est"].iloc[0]) for e in ests]
    bias5 = [float(rf[rf["estimator"] == e]["mean_est"].iloc[0]) - 0.25 for e in ests]

    ax2.bar(x2 - w / 2, bias0, width=w, color=PALETTE["naive"], label=r"Bias at $\sigma_\tau = 0$")
    ax2.bar(x2 + w / 2, bias5, width=w, color=PALETTE["good"], label=r"Bias at $\sigma_\tau = 0.5$")
    ax2.axhline(0.0, color="black", linewidth=1.0)
    ax2.axhline(-0.034439, color="#7F8C8D", linestyle="--", linewidth=1.2, label=r"Theory pull ($-0.0344$)")
    for xi, (v0, v5) in enumerate(zip(bias0, bias5)):
        ax2.text(xi - w / 2, v0 - 0.0022 if v0 < -0.005 else v0 + 0.0018, f"{v0:+.3f}", ha="center", va="top" if v0 < -0.005 else "bottom", fontsize=8)
        ax2.text(xi + w / 2, v5 - 0.0022 if v5 < -0.005 else v5 + 0.0018, f"{v5:+.3f}", ha="center", va="top" if v5 < -0.005 else "bottom", fontsize=8)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(elbls)
    ax2.set_ylim(-0.046, 0.026)
    ax2.set_ylabel(r"Bias in $\hat{\sigma}_\tau^2$ relative to $\sigma_\tau^2$")
    ax2.set_title("(b) Round-Varying Fatigue Bias (Prop. 7)")
    ax2.legend(loc="upper left", fontsize=8, frameon=True)
    ax2.grid(True, axis="y", alpha=0.25)

    # Panel C: Respondent FE (Prop. 8 & Remark 7 guardrail)
    fe = st[(st["stress_group"] == "respondent_fe") & (st["q"] == 0.0)].copy()
    fe_items = [
        ("fe_J3_p0.5_sig0.0_eta0.0", "$J=3$\n$p=0.5$\n$\\eta=0$"),
        ("fe_J3_p0.2_sig0.0_eta0.0", "$J=3$\n$p=0.2$\n$\\eta=0$"),
        ("fe_J5_p0.5_sig0.0_eta0.0", "$J=5$\n$p=0.5$\n$\\eta=0$"),
        ("fe_J10_p0.2_sig0.0_eta0.0", "$J=10$\n$p=0.2$\n$\\eta=0$"),
        ("fe_J3_p0.5_sig0.0_eta1.0", "$J=3$\n$p=0.5$\n$\\eta=1$"),
        ("fe_J3_p0.2_sig0.0_eta1.0", "$J=3$\n$p=0.2$\n$\\eta=1$"),
    ]
    x3 = np.arange(len(fe_items))
    fe_rej = [float(fe[fe["scenario"] == s]["rej_rate"].iloc[0]) for s, _ in fe_items]
    colors3 = [PALETTE["good"]] * 4 + [PALETTE["neutral"], PALETTE["lme"]]
    bars3 = ax3.bar(x3, fe_rej, width=0.58, color=colors3)
    ax3.axhline(0.05, color="black", linestyle="--", linewidth=1.1, label=r"Nominal $\alpha = 0.05$")
    for bar in bars3:
        h = bar.get_height()
        ax3.text(
            bar.get_x() + bar.get_width() / 2, h + 0.015, f"{h:.3f}",
            ha="center", va="bottom", fontsize=8,
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", pad=0.4),
        )
    ax3.set_xticks(x3)
    ax3.set_xticklabels([l for _, l in fe_items], fontsize=7.8)
    ax3.set_ylim(0.0, 0.55)
    ax3.set_ylabel(r"Null rejection rate ($\sigma_\tau = 0$)")
    ax3.set_title("(c) Respondent FE Size & Remark 7 Guardrail")
    ax3.legend(loc="upper left", fontsize=8, frameon=True)
    ax3.grid(True, axis="y", alpha=0.25)

    fig.suptitle("Assumption Stress Tests: Carryover, Fatigue/Round Effects, and Respondent Fixed Effects ($N=500$)",
                 fontsize=12.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_pair(fig, "fig4_stress_carryover_round_fe")


def make_fig5_lme4() -> None:
    lme = pd.read_csv(RES_DIR / "benchmarks_lme4.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.1))

    # Panel A: Null size control
    null = lme[lme["sigma_tau"] == 0.0].copy()
    labels_a = ["$J=3$\nNormal", "$J=5$\nNormal", "$J=10$\nNormal",
                "$J=3$\nWithin-\nnoise", "$J=5$\nWithin-\nnoise", "$J=10$\nWithin-\nnoise"]
    order_a = [(3, "normal"), (5, "normal"), (10, "normal"),
               (3, "within_noise"), (5, "within_noise"), (10, "within_noise")]
    c4_sz, lme_mix_sz, lme_chi_sz = [], [], []
    for J, dgp in order_a:
        r = null[(null["J"] == J) & (null["dgp"] == dgp)].iloc[0]
        c4_sz.append(float(r["c4_rej"]))
        lme_mix_sz.append(float(r["lme_rej_mix"]))
        lme_chi_sz.append(float(r["lme_rej_chi2"]))

    x = np.arange(len(order_a))
    w = 0.28
    b1 = ax1.bar(x - w, c4_sz, width=w, color=PALETTE["good"], label=r"Proposed C4 test $T$")
    b2 = ax1.bar(x, lme_mix_sz, width=w, color=PALETTE["lme"], label=r"lme4 LRT (50:50 $\chi^2_1:\chi^2_2$)")
    b3 = ax1.bar(x + w, lme_chi_sz, width=w, color="#E67E22", label=r"lme4 LRT ($\chi^2_2$)")
    ax1.axhline(0.05, color="black", linestyle="--", linewidth=1.1, label=r"Nominal $\alpha=0.05$")
    for bi, bars in enumerate([b1, b2]):
        for bar in bars:
            h = bar.get_height()
            y_off = 0.022 if (h < 0.1 and bi == 1) else 0.015
            ax1.text(
                bar.get_x() + bar.get_width() / 2, h + y_off, f"{h:.2f}",
                ha="center", va="bottom", fontsize=7.2,
                bbox=dict(facecolor="white", alpha=0.75, edgecolor="none", pad=0.3),
            )
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels_a, fontsize=8.3)
    ax1.set_ylim(0.0, 1.14)
    ax1.set_ylabel(r"Type I error rate under $\sigma_\tau^2 = 0$")
    ax1.set_title("(a) Null Size Control: Homoskedastic vs. Within-Respondent Noise")
    ax1.legend(loc="upper left", fontsize=8, frameon=True)
    ax1.grid(True, axis="y", alpha=0.25)

    # Panel B: RMSE comparison with clean 3-line x-tick labels
    het = lme[lme["sigma_tau"] > 0.0].copy()
    order_b = [
        (5, 0.25, "normal", "$J=5$\n$\\sigma=0.25$\nNormal"),
        (5, 0.25, "skewed", "$J=5$\n$\\sigma=0.25$\nSkewed"),
        (5, 0.25, "within_noise", "$J=5$\n$\\sigma=0.25$\nWithin-noise"),
        (10, 0.25, "normal", "$J=10$\n$\\sigma=0.25$\nNormal"),
        (10, 0.25, "within_noise", "$J=10$\n$\\sigma=0.25$\nWithin-noise"),
        (5, 0.50, "normal", "$J=5$\n$\\sigma=0.50$\nNormal"),
        (5, 0.50, "skewed", "$J=5$\n$\\sigma=0.50$\nSkewed"),
    ]
    x2 = np.arange(len(order_b))
    w2 = 0.36
    c4_rmse = [float(het[(het["J"] == J) & (het["sigma_tau"] == s) & (het["dgp"] == d)]["c4_rmse"].iloc[0]) for J, s, d, _ in order_b]
    lme_rmse = [float(het[(het["J"] == J) & (het["sigma_tau"] == s) & (het["dgp"] == d)]["lme_rmse"].iloc[0]) for J, s, d, _ in order_b]
    ax2.bar(x2 - w2 / 2, c4_rmse, width=w2, color=PALETTE["good"], label=r"Proposed C4 $\hat{\sigma}_\tau^2$ (~460$\times$ faster)")
    ax2.bar(x2 + w2 / 2, lme_rmse, width=w2, color=PALETTE["lme"], label=r"lme4 REML random-slope $\hat{\sigma}_\tau^2$")
    for xi, (vc, vl) in enumerate(zip(c4_rmse, lme_rmse)):
        ax2.text(xi - w2 / 2, vc + 0.002, f"{vc:.3f}", ha="center", va="bottom", fontsize=7.6)
        ax2.text(xi + w2 / 2, vl + 0.002, f"{vl:.3f}", ha="center", va="bottom", fontsize=7.6)
    ax2.set_xticks(x2)
    ax2.set_xticklabels([lbl for _, _, _, lbl in order_b], fontsize=8.0)
    ax2.set_ylim(0.0, 0.114)
    ax2.set_ylabel(r"RMSE of $\hat{\sigma}_\tau^2$")
    ax2.set_title("(b) Estimation Efficiency (RMSE) Under Heterogeneity")
    ax2.legend(loc="upper left", fontsize=8, frameon=True)
    ax2.grid(True, axis="y", alpha=0.25)

    fig.suptitle(r"Benchmark vs. R lme4 Random-Slope Mixed Model ($N=500$, 5,000 reps/cell)",
                 fontsize=12.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_pair(fig, "fig5_benchmark_lme4")


def make_fig6_se_if() -> None:
    vg = pd.read_csv(RES_DIR / "validation_grid.csv")
    bm = pd.read_csv(RES_DIR / "benchmarks_ccv_boot.csv")
    cb = bm[bm["benchmark"] == "cluster_bootstrap"].copy()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 4.8))

    # Panel A
    ax1.scatter(cb["cov_sig_boot_norm"], cb["cov_sig_if"], s=55, color=PALETTE["good"], edgecolor="black", linewidth=0.6, zorder=4, label="Normal-approx bootstrap vs. IF Wald")
    ax1.scatter(cb["cov_sig_boot_pct"], cb["cov_sig_if"], s=50, marker="^", color=PALETTE["naive"], edgecolor="black", linewidth=0.5, zorder=3, label="Percentile bootstrap vs. IF Wald")
    lims = [0.88, 0.96]
    ax1.plot(lims, lims, "k--", linewidth=1.0, alpha=0.7, label="45° identity")
    ax1.set_xlim(lims)
    ax1.set_ylim(lims)
    ax1.set_xlabel(r"Cluster bootstrap 95% CI coverage for $\sigma_\tau^2$")
    ax1.set_ylabel(r"Influence-function Wald 95% CI coverage ($\mathrm{SE}_{\mathrm{IF}}$)")
    ax1.set_title(r"(a) $\mathrm{SE}_{\mathrm{IF}}$ vs. Cluster Bootstrap (mean SE ratio: "
                  f"{cb['ratio_se_if_to_boot'].min():.3f}–{cb['ratio_se_if_to_boot'].max():.3f})")
    ax1.legend(loc="lower right", fontsize=8, frameon=True)
    ax1.grid(True, alpha=0.25)

    # Panel B
    sub = vg[(vg["J"] == 10) & (vg["sigma_tau"] == 1.0) & (vg["q"] == 0.0)].copy()
    curves = [
        (0.5, "normal", r"$p=0.5$, Normal", PALETTE["good"], "o", "-"),
        (0.5, "two_point", r"$p=0.5$, Two-point", PALETTE["c2"], "s", "-"),
        (0.5, "skewed", r"$p=0.5$, Skewed", PALETTE["cr0"], "^", "--"),
        (0.2, "normal", r"$p=0.2$, Normal", PALETTE["naive"], "D", "-."),
        (0.2, "skewed", r"$p=0.2$, Skewed", PALETTE["lme"], "v", ":"),
    ]
    ax2.axhline(0.95, color="black", linewidth=1.0, alpha=0.65)
    ax2.axhspan(0.95 - 3 * 0.0031, 0.95 + 3 * 0.0031, color="#CCCCCC", alpha=0.25, label=r"$0.95 \pm 3\,\mathrm{MCSE}$")
    for p_val, dist, lbl, col, mk, ls in curves:
        g = sub[(sub["p"] == p_val) & (sub["dist"] == dist)].sort_values("N")
        ax2.plot(g["N"], g["cov_sig_if"], marker=mk, linestyle=ls, linewidth=2.0, markersize=6, color=col, label=lbl)
    ax2.set_xscale("log")
    ax2.set_xticks([200, 500, 1000, 2000])
    ax2.xaxis.set_major_formatter(mticker.ScalarFormatter())
    ax2.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax2.set_ylim(0.83, 0.97)
    ax2.set_xlabel("Respondents ($N$, log scale)")
    ax2.set_ylabel(r"Symmetric Wald CI coverage for $\sigma_\tau^2$")
    ax2.set_title(r"(b) Finite-Sample Skewness of Wald CI for $\hat{\sigma}_\tau^2$ ($J=10, \sigma_\tau=1$)")
    ax2.legend(loc="lower right", fontsize=8, frameon=True)
    ax2.grid(True, alpha=0.25)

    fig.suptitle(r"Influence-Function Inference Diagnostics for $\hat{\sigma}_\tau^2$: Exact SE Calibration vs. Finite-Sample Skewness",
                 fontsize=12.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    save_pair(fig, "fig6_se_if_diagnostics")


def main() -> None:
    make_fig1_power_map()
    make_fig2_coverage_vs_q()
    make_fig3_conjoint()
    make_fig4_stress_tests()
    make_fig5_lme4()
    make_fig6_se_if()
    print("Generated 6 polished PNG+SVG figure pairs in", OUT_DIR)


if __name__ == "__main__":
    main()
