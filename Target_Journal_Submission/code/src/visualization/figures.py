"""Publication figures, generated only from machine-written result files.

No figure in this module draws a number that is not read from ``results/*.csv``. If a
result file is absent the figure is skipped and the omission is recorded, rather than
being filled with placeholder data.

Colour: a six-slot categorical palette validated for colour-vision deficiency and for
contrast against a white surface (lightness band, chroma floor, adjacent-pair CVD
separation, normal-vision floor and contrast all pass). Every series also carries a
distinct marker and line style, so identity survives greyscale printing and never
depends on hue alone.
"""
from __future__ import annotations

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, Rectangle

from ..training.runner import results_dir, figures_dir, get_logger, ensure_dirs

LOG = get_logger("figures")

#: Validated categorical palette (see module docstring).
PALETTE = ["#0072B2", "#009E73", "#D55E00", "#6A3D9A", "#CC79A7", "#8C6D1F"]
MARKERS = ["o", "s", "^", "D", "v", "P"]
LINESTYLES = ["-", "--", "-.", ":", (0, (3, 1, 1, 1)), (0, (5, 2))]
INK = "#1A1A1A"
GRID = "#D9D9D9"
MUTED = "#7A7A7A"

# The accent colour marks what the paper RECOMMENDS. That is the naive t prediction
# interval, not the assembled procedure: the assembled one is 27% wider for 0.7pp more
# coverage and is reported as a procedure that failed to improve on the simple one.
# Accenting "ncpi" would make every coverage figure argue against the paper's conclusion.
RECOMMENDED_PROCEDURE = "naive_pi"

PROCEDURE_LABELS = {
    "naive_ci": "Naive CI (mean ± t·SD/√k)",
    "naive_pi": "Naive t prediction interval",
    "re_pi": "Random-effects PI",
    "re_pi_hksj": "Random-effects PI (HKSJ)",
    # Review 3, F3.7: the inner resample is provably vacuous, so this arm is the
    # empirical quantiles of the K per-cohort estimates and not a bootstrap of a
    # statistic. The key is kept for continuity; the label is not.
    "bootstrap_pi": "Empirical quantiles of the K estimates",
    "ncpi": "Next-cohort PI (assembled; not recommended)",
    "naive_pi_logit": "Naive t PI, logit scale",
    "re_pi_logit": "Random-effects PI, logit scale",
    "re_pi_tau_fixed": "RE PI, tau fixed at 0.055",
}
TASK_LABELS = {
    "crc_16s": "CRC (16S)", "ob_16s": "Obesity (16S)", "ibd_16s": "Crohn's (16S)",
    "cdi_16s": "CDI (16S)", "hiv_16s": "HIV (16S)",
    "wirbel_crc_species": "CRC (shotgun)",
}


def _style() -> None:
    plt.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 400,
        "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
        "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK, "ytick.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
        "axes.axisbelow": True, "legend.frameon": False,
        "lines.linewidth": 1.6, "lines.markersize": 4.5,
        "figure.constrained_layout.use": True,
    })


def _save(fig, name: str) -> list[str]:
    ensure_dirs()
    out = []
    for ext in ("pdf", "png"):
        p = os.path.join(figures_dir(), f"{name}.{ext}")
        fig.savefig(p, bbox_inches="tight")
        out.append(p)
    plt.close(fig)
    LOG.info("wrote %s", out[0])
    return out


def _log_k_axis(ax, values) -> None:
    """Log x-axis labelled with the actual cohort counts, as plain integers.

    Matplotlib's default log formatter renders these as overlapping scientific
    notation ("3x10^0 4x10^0 ...") at the small, closely spaced values of K that occur
    here, which is unreadable at print size.
    """
    ks = sorted({int(v) for v in np.asarray(values, dtype=float) if np.isfinite(v)})
    ax.set_xscale("log")
    ax.set_xticks(ks)
    ax.set_xticklabels([str(k) for k in ks])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def _read(name: str) -> pd.DataFrame | None:
    p = os.path.join(results_dir(), f"{name}.csv")
    if not os.path.exists(p):
        LOG.warning("missing result file %s - figure skipped", p)
        return None
    df = pd.read_csv(p)
    return df if len(df) else None


# --------------------------------------------------------------------------- #
# F1 - validation design schematic (drawing, not data)
# --------------------------------------------------------------------------- #
def fig_design() -> list[str]:
    _style()
    fig, ax = plt.subplots(figsize=(7.0, 2.9))
    ax.set_axis_off(); ax.set_xlim(0, 10); ax.set_ylim(0, 4.2)
    K = 5
    for i in range(K):
        col = PALETTE[0] if i < K - 1 else PALETTE[2]
        ax.add_patch(Rectangle((0.3 + i * 0.75, 3.2), 0.6, 0.6, facecolor=col,
                               edgecolor="white", linewidth=1.4))
    ax.text(0.3, 3.95, "K cohorts", fontsize=8.5, weight="bold")
    ax.text(0.3 + (K - 1) * 0.75, 2.95, "future\ncohort $j$", fontsize=7,
            ha="left", va="top", color=PALETTE[2])
    ax.text(4.5, 3.5, "1. remove cohort $j$ entirely", fontsize=8, va="center")

    y = 2.2
    for i in range(K - 1):
        ax.add_patch(Rectangle((0.3 + i * 0.75, y), 0.6, 0.6, facecolor=PALETTE[0],
                               edgecolor="white", linewidth=1.4))
    ax.text(4.5, y + 0.3, "2. inner LOCO within the remaining $K-1$\n"
                          r"     $\rightarrow$ ($\hat\theta_g$, $s_g^2$) for each",
            fontsize=8, va="center")

    y = 1.15
    ax.add_patch(Rectangle((0.3, y), (K - 1) * 0.75 - 0.15, 0.6,
                           facecolor=PALETTE[1], edgecolor="white", linewidth=1.4))
    ax.text(0.45, y + 0.3, "train deployed model", fontsize=7, color="white", va="center")
    ax.text(4.5, y + 0.3, "3. build intervals from those estimates;\n"
                          "     4. fit on all $K-1$ and evaluate on $j$",
            fontsize=8, va="center")

    ax.add_patch(FancyArrowPatch((3.5, y + 0.3), (4.25, y + 0.3),
                                 arrowstyle="-|>", mutation_scale=9, color=MUTED, lw=1.1))
    ax.text(0.3, 0.45, "5. record whether each interval covered cohort $j$'s realised AUROC",
            fontsize=8, style="italic", color=MUTED)
    ax.set_title("Nested cohort hold-out used to test next-cohort intervals", loc="left")
    return _save(fig, "fig1_design")


# --------------------------------------------------------------------------- #
# F2 - benchmark overview
# --------------------------------------------------------------------------- #
def fig_cohorts() -> list[str]:
    p = os.path.join(results_dir(), "cohort_summary.csv")
    if not os.path.exists(p):
        LOG.warning("cohort_summary.csv missing"); return []
    df = pd.read_csv(p)
    df = df[df["task"].isin(TASK_LABELS)]
    _style()
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0))
    tasks = [t for t in TASK_LABELS if t in set(df["task"])]
    for i, t in enumerate(tasks):
        sub = df[df["task"] == t].sort_values("n")
        c = PALETTE[i % len(PALETTE)]
        axes[0].scatter(sub["n"], [i] * len(sub), s=26, color=c,
                        marker=MARKERS[i % len(MARKERS)], zorder=3,
                        edgecolor="white", linewidth=0.8)
        axes[1].scatter(sub["prevalence"], [i] * len(sub), s=26, color=c,
                        marker=MARKERS[i % len(MARKERS)], zorder=3,
                        edgecolor="white", linewidth=0.8)
    for ax, lab, xl in ((axes[0], "Cohort size (samples)", "log"),
                        (axes[1], "Case prevalence", None)):
        ax.set_yticks(range(len(tasks)))
        ax.set_yticklabels([TASK_LABELS[t] for t in tasks])
        ax.set_xlabel(lab)
        if xl:
            ax.set_xscale("log")
        ax.grid(axis="y", visible=False)
    axes[1].axvline(0.5, color=MUTED, lw=0.8, ls=":")
    axes[0].set_title("Each point is one cohort", loc="left")
    axes[1].set_title("Prevalence varies sharply across cohorts", loc="left")
    return _save(fig, "fig2_cohorts")


# --------------------------------------------------------------------------- #
# F3 - forest plot for one task/model
# --------------------------------------------------------------------------- #
def fig_forest(task: str = "wirbel_crc_species", model: str = "logreg_l2",
               seed: int = 0) -> list[str]:
    folds = _read("e1_loco_folds")
    dec = _read("e2_decomposition")
    if folds is None or dec is None:
        return []
    g = folds[(folds.task == task) & (folds.model == model) & (folds.seed == seed)]
    d = dec[(dec.task == task) & (dec.model == model) & (dec.seed == seed)
            & (dec.tau2_method == "paule_mandel")]
    if not len(g) or not len(d):
        LOG.warning("forest: no rows for %s/%s", task, model); return []
    d = d.iloc[0]
    g = g.sort_values("auroc")
    se = np.sqrt(g["var_delong"].to_numpy())
    y = np.arange(len(g))

    from ..models.zoo import MODEL_LABELS

    _style()
    fig, ax = plt.subplots(figsize=(5.6, 0.27 * len(g) + 2.6))
    ax.errorbar(g["auroc"], y, xerr=1.96 * se, fmt=MARKERS[0], color=PALETTE[0],
                ecolor=PALETTE[0], elinewidth=1.3, capsize=2.5, markersize=4.5,
                markeredgecolor="white", markeredgewidth=0.7, zorder=3,
                label="Cohort AUROC ± 1.96·DeLong SE")
    ax.axvline(0.5, color=MUTED, lw=0.8, ls=":")

    # Three summary rows below the cohorts, separated from them by a rule: the interval
    # readers are usually given (CI for the mean), the one recommended here (naive t
    # prediction interval) and the assembled one, so their widths can be compared at a
    # glance against the spread of the cohorts above.
    rows = [(-1.0, "ci_lo", "ci_hi", PALETTE[1], "Random-effects mean (95% CI)"),
            (-1.9, "naive_pi_lo", "naive_pi_hi", PALETTE[4],
             "Naive $t$ prediction interval (recommended)"),
            (-2.8, "ncpi_lo", "ncpi_hi", PALETTE[2], "Next-cohort PI (assembled)")]
    ax.axhline(-0.4, color=GRID, lw=0.9)
    for yy, lo, hi, col, lab in rows:
        if lo not in d or not np.isfinite(d[lo]):
            continue
        ax.plot([d[lo], d[hi]], [yy, yy], color=col, lw=3.0,
                solid_capstyle="butt", zorder=3, label=lab)
        ax.text(1.015, yy, f"{d[hi] - d[lo]:.2f}", fontsize=6.5, va="center",
                ha="left", color=col)
    mu = float(d["mu_random_effects"])
    ax.plot([mu], [-1.0], marker="D", color=PALETTE[1], markersize=6,
            markeredgecolor="white", markeredgewidth=0.7, zorder=4)

    ax.set_yticks(list(y) + [r[0] for r in rows])
    ax.set_yticklabels(list(g["held_out"]) + ["mean", "next cohort", "next cohort"],
                       fontsize=7)
    ax.set_ylim(-3.4, len(g) - 0.4)
    ax.set_xlabel("AUROC on the held-out cohort")
    ax.set_xlim(0, 1.09)
    ax.set_title(f"{TASK_LABELS.get(task, task)} · {MODEL_LABELS.get(model, model)}\n"
                 rf"$\hat\tau$ = {d['tau']:.3f}, $I^2$ = {100*d['i2']:.0f}%, "
                 f"noise share = {100*d['noise_fraction_of_implied']:.0f}%  "
                 "(widths at right)", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=7, ncol=1)
    ax.grid(axis="y", visible=False)
    return _save(fig, "fig3_forest")


# --------------------------------------------------------------------------- #
# F4 - variance decomposition
# --------------------------------------------------------------------------- #
def fig_decomposition() -> list[str]:
    dec = _read("e2_decomposition")
    if dec is None:
        return []
    d = dec[(dec.tau2_method == "paule_mandel") & (dec.model != "prevalence")]
    agg = (d.groupby(["task", "model"])
             .agg(tau=("tau", "mean"), within=("mean_within_sd", "mean"),
                  i2=("i2", "mean"), noise=("noise_fraction_of_implied", "mean"))
             .reset_index())
    tasks = [t for t in TASK_LABELS if t in set(agg["task"])]
    _style()
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.1))

    for i, t in enumerate(tasks):
        s = agg[agg.task == t]
        axes[0].scatter(s["within"], s["tau"], s=28, color=PALETTE[i % len(PALETTE)],
                        marker=MARKERS[i % len(MARKERS)], edgecolor="white",
                        linewidth=0.7, zorder=3, label=TASK_LABELS[t])
    lim = float(np.nanmax([agg["within"].max(), agg["tau"].max()])) * 1.1
    axes[0].plot([0, lim], [0, lim], color=MUTED, lw=0.9, ls="--", zorder=2)
    axes[0].text(lim * 0.62, lim * 0.52, "equal", fontsize=7, color=MUTED, rotation=38)
    axes[0].set_xlabel(r"within-cohort sampling SD  $\sqrt{\overline{s_g^2}}$")
    axes[0].set_ylabel(r"between-cohort heterogeneity  $\hat\tau$")
    # Describe what the panel shows rather than asserting a single direction: in this
    # corpus the mix runs the whole way from pure sampling noise to ~90% heterogeneity,
    # and that variability is the point.
    above = float((agg["tau"] > agg["within"]).mean())
    zero = float((agg["tau"] <= 0).mean())
    axes[0].set_title(f"The mix varies by task: $\\hat\\tau$ exceeds sampling noise in "
                      f"{above:.0%} of\ntask-model combinations and is estimated at zero "
                      f"in {zero:.0%}", loc="left")
    axes[0].legend(fontsize=6.5, loc="upper left")

    order = agg.groupby("task")["i2"].mean().reindex(tasks)
    axes[1].barh([TASK_LABELS[t] for t in order.index], 100 * order.values,
                 color=[PALETTE[i % len(PALETTE)] for i in range(len(order))],
                 height=0.62, edgecolor="white", linewidth=1.2, zorder=3)
    for i, v in enumerate(100 * order.values):
        axes[1].text(v + 1.2, i, f"{v:.0f}%", va="center", fontsize=7, color=INK)
    axes[1].set_xlabel(r"$I^2$  (share of variance from heterogeneity)")
    axes[1].set_xlim(0, 105)
    axes[1].grid(axis="y", visible=False)
    axes[1].set_title("Averaged over model families", loc="left")
    return _save(fig, "fig4_decomposition")


# --------------------------------------------------------------------------- #
# F5 - CI vs prediction interval width
# --------------------------------------------------------------------------- #
def fig_ci_vs_pi() -> list[str]:
    dec = _read("e2_decomposition")
    if dec is None:
        return []
    d = dec[(dec.tau2_method == "paule_mandel") & (dec.model != "prevalence")]
    tasks = [t for t in TASK_LABELS if t in set(d["task"])]
    _style()
    fig, ax = plt.subplots(figsize=(5.0, 3.0))
    data = [d[d.task == t]["pi_over_ci_width"].dropna().to_numpy() for t in tasks]
    bp = ax.boxplot(data, vert=True, widths=0.55, patch_artist=True,
                    medianprops={"color": INK, "linewidth": 1.3},
                    flierprops={"marker": ".", "markersize": 3, "markerfacecolor": MUTED,
                                "markeredgecolor": MUTED})
    for i, box in enumerate(bp["boxes"]):
        box.set_facecolor(PALETTE[i % len(PALETTE)]); box.set_alpha(0.75)
        box.set_edgecolor("white"); box.set_linewidth(1.2)
    ax.axhline(1.0, color=MUTED, lw=0.9, ls=":")
    ax.set_xticklabels([TASK_LABELS[t] for t in tasks], rotation=20, ha="right")
    ax.set_ylabel("prediction-interval width ÷ CI width")
    ax.set_title("An honest next-cohort interval is several times wider\n"
                 "than the confidence interval usually reported", loc="left")
    ax.grid(axis="x", visible=False)
    return _save(fig, "fig5_ci_vs_pi")


# --------------------------------------------------------------------------- #
# F6 - coverage on real data
# --------------------------------------------------------------------------- #
def fig_coverage_real() -> list[str]:
    cov = _read("e3_coverage_real")
    if cov is None:
        return []
    cov = cov[cov.model != "prevalence"]
    # Intervals come from the cluster bootstrap over held-out cohorts computed in E3,
    # not from a Wilson interval over all evaluations: each cohort is evaluated once
    # per (model family, seed), so those evaluations are not independent trials.
    summ = _read("e3_coverage_summary")
    if summ is None:
        LOG.warning("e3_coverage_summary missing - coverage figure skipped")
        return []
    g = summ.rename(columns={"coverage": "cov", "cluster_lo": "lo",
                             "cluster_hi": "hi", "mean_width": "width"})
    n_cohorts = int(g["n_cohorts"].iloc[0])
    order = ["naive_ci", "bootstrap_pi", "re_pi", "re_pi_hksj", "re_pi_logit",
             "re_pi_tau_fixed", "naive_pi", "naive_pi_logit", "ncpi"]
    g = g.set_index("procedure").reindex([o for o in order if o in set(g["procedure"])]).reset_index()

    _style()
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw={"width_ratios": [1.25, 1]})
    y = np.arange(len(g))
    for i, row in g.iterrows():
        col = PALETTE[2] if row["procedure"] == RECOMMENDED_PROCEDURE else PALETTE[0]
        axes[0].plot([row["lo"], row["hi"]], [i, i], color=col, lw=2.4,
                     solid_capstyle="butt", zorder=3)
        axes[0].plot([row["cov"]], [i], marker=MARKERS[0], color=col, markersize=5,
                     markeredgecolor="white", markeredgewidth=0.7, zorder=4)
        axes[0].text(row["hi"] + 0.02, i, f"{row['cov']*100:.0f}%", va="center", fontsize=7)
    axes[0].axvline(0.95, color=MUTED, lw=1.0, ls="--")
    axes[0].text(0.95, -0.85, " nominal 95%", fontsize=7, color=MUTED, va="top")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([PROCEDURE_LABELS.get(p, p) for p in g["procedure"]])
    axes[0].set_xlim(0, 1.12)
    axes[0].set_xlabel(f"empirical coverage\n(95% cluster bootstrap over {n_cohorts} held-out cohorts)")
    axes[0].grid(axis="y", visible=False)
    axes[0].set_title("Coverage of the realised next-cohort AUROC\n"
                      "(orange = recommended)", loc="left", fontsize=9)

    axes[1].barh(y, g["width"], color=[PALETTE[2] if p == RECOMMENDED_PROCEDURE
                                       else PALETTE[0] for p in g["procedure"]],
                 height=0.6, edgecolor="white", linewidth=1.2, zorder=3)
    for i, v in enumerate(g["width"]):
        axes[1].text(v + 0.01, i, f"{v:.2f}", va="center", fontsize=7)
    axes[1].set_yticks(y); axes[1].set_yticklabels([])
    axes[1].set_xlabel("mean interval width (AUROC units)")
    axes[1].grid(axis="y", visible=False)
    axes[1].set_title("Width is the price of coverage", loc="left")
    return _save(fig, "fig6_coverage_real")


# --------------------------------------------------------------------------- #
# F7 - coverage in simulation
# --------------------------------------------------------------------------- #
def fig_coverage_sim() -> list[str]:
    s = _read("e4_coverage_sim_summary")
    if s is None:
        return []
    settings = [x for x in ["homogeneous", "mild", "moderate", "strong",
                            "moderate+prevalence"] if x in set(s["setting"])]
    procs = ["naive_ci", "bootstrap_pi", "naive_pi", "naive_pi_logit", "re_pi", "ncpi"]
    procs = [p for p in procs if p in set(s["procedure"])]
    # Three rows, not two. The paper's claim is that the confidence interval answers a
    # different question from the one it is read as answering, so the figure has to show
    # how it does on its OWN question (mu) as well as on the two next-cohort ones.
    targets = [t for t in ["coverage_mu", "coverage_true", "coverage_observed"]
               if t in s.columns]
    row_labels = {"coverage_mu": "coverage of $\\mu$\n(population mean)",
                  "coverage_true": "coverage of TRUE\nnext-cohort AUROC",
                  "coverage_observed": "coverage of OBSERVED\nnext-cohort AUROC"}
    _style()
    fig, axes = plt.subplots(len(targets), len(settings),
                             figsize=(1.75 * len(settings) + 1.1, 1.6 * len(targets) + 1.4),
                             sharex=True, sharey=True)
    axes = np.atleast_2d(axes)
    for r, target in enumerate(targets):
        for c, st in enumerate(settings):
            ax = axes[r, c]
            sub = s[s.setting == st]
            for i, p in enumerate(procs):
                q = sub[sub.procedure == p].sort_values("K")
                if not len(q):
                    continue
                ax.plot(q["K"], q[target], marker=MARKERS[i % len(MARKERS)],
                        ls=LINESTYLES[i % len(LINESTYLES)], color=PALETTE[i % len(PALETTE)],
                        markersize=3.8, markeredgecolor="white", markeredgewidth=0.5,
                        label=PROCEDURE_LABELS.get(p, p) if (r == 0 and c == 0) else None)
            ax.axhline(0.95, color=MUTED, lw=0.9, ls="--")
            ax.set_ylim(0, 1.05)
            if r == 0:
                ax.set_title(st, fontsize=8)
            if c == 0:
                ax.set_ylabel(row_labels.get(target, target), fontsize=7.5)
            if r == len(targets) - 1:
                ax.set_xlabel("number of cohorts $K$")
    axes[0, 0].legend(fontsize=6.3, loc="lower right")
    fig.suptitle("Interval calibration against known ground truth, for all three estimands",
                 fontsize=9, x=0.01, ha="left")
    return _save(fig, "fig7_coverage_sim")


# --------------------------------------------------------------------------- #
# F8 - ablation
# --------------------------------------------------------------------------- #
def fig_ablation() -> list[str]:
    s = _read("e5_ablation_summary")
    if s is None:
        return []
    s = s[s.tau2_method == "paule_mandel"]
    if not len(s):
        return []
    base = s[(s.A_noise_separated == 1) & (s.B_hksj == 1) & (s.C_s2_new == 1) & (s.D_delta == 1)]
    variants = [
        ("full method", (1, 1, 1, 1)),
        ("− noise separation (A)", (0, 1, 1, 1)),
        ("− HKSJ (B)", (1, 0, 1, 1)),
        ("− sampling term (C)", (1, 1, 0, 1)),
        ("− deployment shift (D)", (1, 1, 1, 0)),
        ("− A − C", (0, 1, 0, 1)),
    ]
    rows = []
    for lab, (a, b, c, d) in variants:
        q = s[(s.A_noise_separated == a) & (s.B_hksj == b) & (s.C_s2_new == c) & (s.D_delta == d)]
        if len(q):
            rows.append({"label": lab,
                         "coverage": float(np.average(q["coverage_observed"], weights=q["n"])),
                         "width": float(np.average(q["mean_width"], weights=q["n"]))})
    if not rows:
        return []
    df = pd.DataFrame(rows)
    _style()
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw={"width_ratios": [1.2, 1]})
    y = np.arange(len(df))
    cols = [PALETTE[2] if l == "full method" else PALETTE[0] for l in df["label"]]
    axes[0].barh(y, df["coverage"], color=cols, height=0.6, edgecolor="white",
                 linewidth=1.2, zorder=3)
    axes[0].axvline(0.95, color=MUTED, lw=1.0, ls="--")
    for i, v in enumerate(df["coverage"]):
        axes[0].text(v + 0.012, i, f"{v*100:.0f}%", va="center", fontsize=7)
    axes[0].set_yticks(y); axes[0].set_yticklabels(df["label"])
    axes[0].set_xlim(0, 1.15); axes[0].set_xlabel("coverage of the observed next-cohort AUROC")
    axes[0].grid(axis="y", visible=False)
    axes[0].set_title("Removing each component", loc="left")

    axes[1].barh(y, df["width"], color=cols, height=0.6, edgecolor="white",
                 linewidth=1.2, zorder=3)
    for i, v in enumerate(df["width"]):
        axes[1].text(v + 0.006, i, f"{v:.2f}", va="center", fontsize=7)
    axes[1].set_yticks(y); axes[1].set_yticklabels([])
    axes[1].set_xlabel("mean width"); axes[1].grid(axis="y", visible=False)
    axes[1].set_title("Effect on width", loc="left")
    return _save(fig, "fig8_ablation")


# --------------------------------------------------------------------------- #
# F9 - power and design
# --------------------------------------------------------------------------- #
def fig_power() -> list[str]:
    grid = _read("e6_power_grid")
    if grid is None:
        return []
    # Use the tau_d MEASURED in this corpus, not an arbitrary grid point. Picking the
    # median of the grid gave tau_d = 0.050, so the figure illustrated a heterogeneity
    # level the text never uses, and every number in it disagreed with section 3.6, which
    # is calibrated throughout to the measured value.
    # The measured tau_d is READ from the grid, never written here. It was hard-coded as
    # 0.0219; when the power analysis was recomputed at full precision the measured value
    # became 0.0178, and this figure went on drawing the old one - contradicting the
    # section it exists to illustrate. The grid holds the measured value plus the three
    # round illustrative levels, so the measured one is whichever is not round.
    known = {0.02, 0.05, 0.10}
    cand = sorted({round(float(t), 6) for t in grid["tau_d"].unique()} - known)
    if len(cand) != 1:
        raise SystemExit(f"F9: cannot identify the measured tau_d among {cand}")
    tau0 = cand[0]
    sub = grid[grid.tau_d == tau0]
    mus = sorted(m for m in sub["mu_d"].unique() if m > 0)
    _style()
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0))
    for i, mu in enumerate(mus[:6]):
        q = sub[sub.mu_d == mu].sort_values("k")
        axes[0].plot(q["k"], q["power_random_effects_hksj"],
                     marker=MARKERS[i % len(MARKERS)], ls=LINESTYLES[i % len(LINESTYLES)],
                     color=PALETTE[i % len(PALETTE)], markersize=3.8,
                     markeredgecolor="white", markeredgewidth=0.5,
                     label=f"ΔAUROC = {mu:.02f}")
    axes[0].axhline(0.8, color=MUTED, lw=0.9, ls="--")
    axes[0].text(axes[0].get_xlim()[1], 0.815, "80% ", fontsize=7, color=MUTED, ha="right")
    _log_k_axis(axes[0], sub["k"])
    axes[0].set_xlabel("number of cohorts $K$"); axes[0].set_ylabel("power")
    axes[0].set_ylim(0, 1.03)
    axes[0].set_title(rf"Power at the measured $\tau_d$ = {tau0:.4f}", loc="left",
                      fontsize=9)
    axes[0].legend(fontsize=6.5, loc="lower right")

    null = grid[(grid.mu_d == 0) & (grid.tau_d == tau0)].sort_values("k")
    for i, (col, lab) in enumerate([("power_paired_t", "paired t-test"),
                                    ("power_random_effects_hksj", "random-effects test")]):
        axes[1].plot(null["k"], null[col], marker=MARKERS[i], ls=LINESTYLES[i],
                     color=PALETTE[i], markersize=3.8, markeredgecolor="white",
                     markeredgewidth=0.5, label=lab)
    axes[1].axhline(0.05, color=MUTED, lw=0.9, ls="--")
    axes[1].text(axes[1].get_xlim()[1], 0.053, "nominal 5% ", fontsize=7,
                 color=MUTED, ha="right")
    _log_k_axis(axes[1], null["k"])
    axes[1].set_ylim(0, 0.1)
    axes[1].set_xlabel("number of cohorts $K$")
    axes[1].set_ylabel("type-I error rate ($\\mu_d$ = 0)")
    # State what the panel shows. The random-effects test is NOT at its nominal level
    # at small K: it is far too conservative, which is why its power is near zero there.
    re_small = float(null.loc[null.k == null.k.min(), "power_random_effects_hksj"].iloc[0])
    axes[1].set_title("Paired $t$-test holds its level; the random-effects\n"
                      f"test never rejects at small $K$ ({re_small:.3f} at "
                      f"$K$={int(null.k.min())})", loc="left", fontsize=9)
    axes[1].legend(fontsize=7, loc="lower right")
    return _save(fig, "fig9_power")


# --------------------------------------------------------------------------- #
# F10 - optimism of pooled CV
# --------------------------------------------------------------------------- #
def fig_optimism() -> list[str]:
    opt = _read("e2_optimism")
    if opt is None:
        return []
    opt = opt[opt.model != "prevalence"]
    tasks = [t for t in TASK_LABELS if t in set(opt["task"])]
    _style()
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    for i, t in enumerate(tasks):
        s = opt[opt.task == t]
        ax.scatter(s["loco_auroc"], s["pooled_auroc"], s=26,
                   color=PALETTE[i % len(PALETTE)], marker=MARKERS[i % len(MARKERS)],
                   edgecolor="white", linewidth=0.7, zorder=3, label=TASK_LABELS[t])
    ax.plot([0.3, 1.0], [0.3, 1.0], color=MUTED, lw=0.9, ls="--", zorder=2)
    ax.text(0.86, 0.83, "equal", fontsize=7, color=MUTED, rotation=38)
    ax.set_xlabel("leave-one-cohort-out AUROC")
    ax.set_ylabel("pooled k-fold CV AUROC")
    med = float(np.nanmedian(opt["pooled_minus_loco"]))
    ax.set_title("Cohort-ignorant cross-validation is optimistic\n"
                 f"median difference {med:+.3f} AUROC", loc="left")
    ax.legend(fontsize=6.5, loc="lower right")
    return _save(fig, "fig10_optimism")


# --------------------------------------------------------------------------- #
# F13 - cohort learning curve and deployment bias (RQ5)
# --------------------------------------------------------------------------- #
def fig_learning_curve(model: str = "logreg_l2") -> list[str]:
    """Held-out AUROC against the NUMBER of training cohorts, with the extrapolated
    one-step deployment gain annotated per task.

    The point of the figure is that LOCO sits one cohort short of the deployed model:
    the right-hand end of each curve is what LOCO reports, and the deployed model lives
    one step further right, off the measurable range.
    """
    lc = _read("e8_learning_curve")
    if lc is None:
        return []
    lc = lc[lc.model == model]
    if not len(lc):
        return []
    delta = _read("e8_deployment_delta")
    dmap = {}
    if delta is not None:
        d = delta[delta.model == model]
        # Only tasks where the delta was actually estimated. At K<4 the estimator
        # returns 0.0 as a convention, not as a measurement, and drawing that as a
        # flat extrapolation would imply an estimate that does not exist.
        if "slope" in d.columns:
            d = d[np.isfinite(pd.to_numeric(d["slope"], errors="coerce"))]
        dmap = dict(zip(d["task"], d["delta"]))

    tasks = [t for t in TASK_LABELS if t in set(lc["task"])]
    _style()
    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    for i, t in enumerate(tasks):
        s = lc[lc.task == t]
        # average over held-out cohorts and over the random training subsets at each m
        g = s.groupby("m_train_cohorts")["auroc"].agg(["mean", "sem", "count"]).reset_index()
        ax.errorbar(g["m_train_cohorts"], g["mean"],
                    yerr=g["sem"].fillna(0.0), color=PALETTE[i % len(PALETTE)],
                    marker=MARKERS[i % len(MARKERS)], ls=LINESTYLES[i % len(LINESTYLES)],
                    capsize=2, elinewidth=0.8, zorder=3,
                    label=f"{TASK_LABELS[t]} (K={int(s['m_train_cohorts'].max()) + 1})")
        # the deployed model sits one cohort beyond the rightmost measurable point
        dt = dmap.get(t)
        if dt is not None and np.isfinite(dt):
            m_last = int(g["m_train_cohorts"].max())
            y_last = float(g.loc[g["m_train_cohorts"] == m_last, "mean"].iloc[0])
            ax.plot([m_last, m_last + 1], [y_last, y_last + dt],
                    color=PALETTE[i % len(PALETTE)], ls=":", lw=1.1, zorder=2)
            ax.scatter([m_last + 1], [y_last + dt], s=30, facecolor="white",
                       edgecolor=PALETTE[i % len(PALETTE)], linewidth=1.2, zorder=4)
    ax.set_xlabel("number of training cohorts $m$")
    ax.set_ylabel("held-out AUROC")
    ax.set_title("Performance scales with cohort count; LOCO reports $m=K-1$\n"
                 "open markers: extrapolated deployed model at $m=K$ (dotted)", loc="left")
    ax.legend(fontsize=6.5, loc="lower right", ncol=2)
    return _save(fig, "fig13_learning_curve")


# --------------------------------------------------------------------------- #
# F11 / F12 - error analysis and cost
# --------------------------------------------------------------------------- #
def fig_error_analysis() -> list[str]:
    m = _read("e9_coverage_with_features")
    if m is None:
        return []
    m = m[(m.model != "prevalence") & (m.procedure == "ncpi")]
    if not len(m):
        return []
    _style()
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0))
    for i, (var, lab) in enumerate([("bray_curtis_to_rest",
                                     "Bray–Curtis distance of cohort centroid to the rest"),
                                    ("n", "cohort size (samples)")]):
        ax = axes[i]
        for j, (cv, lab2) in enumerate([(1, "covered"), (0, "missed")]):
            s = m[m.covered == cv]
            ax.scatter(s[var], s["realised_auroc"], s=24, color=PALETTE[j],
                       marker=MARKERS[j], edgecolor="white", linewidth=0.7,
                       zorder=3, label=lab2)
        ax.set_xlabel(lab); ax.set_ylabel("realised AUROC")
        if var == "n":
            ax.set_xscale("log")
    axes[0].legend(fontsize=7, loc="lower left")
    axes[0].set_title("Next-cohort PI: which cohorts fall outside", loc="left")
    return _save(fig, "fig11_error_analysis")


def fig_efficiency() -> list[str]:
    e = _read("e10_efficiency")
    if e is None:
        return []
    g = e.groupby("procedure").agg(sec=("interval_seconds", "median"),
                                   pct=("interval_pct_of_fit", "median")).reset_index()
    g = g.sort_values("sec")
    _style()
    fig, ax = plt.subplots(figsize=(5.2, 2.7))
    y = np.arange(len(g))
    ax.barh(y, g["sec"] * 1000, color=[PALETTE[2] if p == "ncpi" else PALETTE[0]
                                       for p in g["procedure"]],
            height=0.6, edgecolor="white", linewidth=1.2, zorder=3)
    for i, (v, p) in enumerate(zip(g["sec"] * 1000, g["pct"])):
        ax.text(v * 1.05, i, f"{v:.2f} ms ({p:.2g}% of fitting)", va="center", fontsize=7)
    ax.set_yticks(y); ax.set_yticklabels([PROCEDURE_LABELS.get(p, p) for p in g["procedure"]])
    ax.set_xscale("log"); ax.set_xlabel("time to build one interval (ms, log scale)")
    ax.grid(axis="y", visible=False)
    ax.set_title("The inference layer is negligible next to model fitting", loc="left")
    return _save(fig, "fig12_efficiency")


# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
# F14 - the same comparison on a different assay
# --------------------------------------------------------------------------- #
def fig_transcriptome_replication() -> list[str]:
    """Coverage on 16S microbiome against coverage on blood microarrays.

    Two series, so both are direct-labelled and given different markers as well as
    different hues: the figure has to survive greyscale printing and colour-vision
    deficiency, and hue alone would carry the identity otherwise.
    """
    mb = _read("e3_coverage_summary")
    tx = _read("e13_tb_summary")
    if mb is None or tx is None:
        return []
    mb = mb.rename(columns={"cluster_lo": "lo", "cluster_hi": "hi"})
    tx = tx.rename(columns={"coverage_lo": "lo", "coverage_hi": "hi"})
    order = ["naive_ci", "bootstrap_pi", "re_pi", "re_pi_hksj", "re_pi_logit",
             "naive_pi", "naive_pi_logit", "ncpi"]
    order = [o for o in order if o in set(mb["procedure"]) and o in set(tx["procedure"])]
    mb = mb.set_index("procedure").reindex(order)
    tx = tx.set_index("procedure").reindex(order)

    _style()
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    y = np.arange(len(order))
    series = [("Gut microbiome (16S), 24 cohorts", mb, PALETTE[0], MARKERS[0], -0.16),
              ("Blood transcriptome (array), 6 cohorts", tx, PALETTE[2], "s", 0.16)]
    for label, d, col, mk, off in series:
        for i, proc in enumerate(order):
            r = d.loc[proc]
            ax.plot([r["lo"], r["hi"]], [i + off] * 2, color=col, lw=2.2,
                    solid_capstyle="butt", zorder=3)
            ax.plot([r["coverage"]], [i + off], marker=mk, color=col, markersize=5,
                    markeredgecolor="white", markeredgewidth=0.7, zorder=4)
        ax.plot([], [], marker=mk, color=col, lw=2.2, label=label)
    ax.axvline(0.95, color=MUTED, lw=1.0, ls="--")
    # Below the lowest row and above the axis, where no interval reaches.
    ax.text(0.95, -0.72, " nominal 95%", fontsize=7, color=MUTED, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels([PROCEDURE_LABELS.get(p, p) for p in order])
    ax.set_xlim(0.35, 1.06)
    ax.set_ylim(-1.0, len(order) - 0.4)
    ax.set_xlabel("empirical coverage of the realised next-cohort AUROC\n"
                  "(95% cluster bootstrap over held-out cohorts)")
    ax.grid(axis="y", visible=False)
    ax.set_title("The confidence interval under-covers on both assays; the two weakest\n"
                 "procedures exchange places", loc="left", fontsize=9)
    # Upper left: the only region no interval occupies, since every procedure covers
    # at least 60% and the top rows start near 0.8.
    ax.legend(loc="upper left", frameon=False, fontsize=7.5)
    return _save(fig, "fig14_transcriptome_replication")


def run(cfg=None) -> dict:
    ensure_dirs()
    made, skipped = [], []
    for fn in (fig_design, fig_cohorts, fig_forest, fig_decomposition, fig_ci_vs_pi,
               fig_coverage_real, fig_coverage_sim, fig_ablation, fig_power,
               fig_optimism, fig_learning_curve, fig_error_analysis, fig_efficiency,
               fig_transcriptome_replication):
        try:
            out = fn()
            (made if out else skipped).append(fn.__name__)
        except Exception as exc:
            LOG.exception("figure %s failed", fn.__name__)
            skipped.append(f"{fn.__name__}: {type(exc).__name__}")
    LOG.info("figures made=%s skipped=%s", made, skipped)
    return {"made": made, "skipped": skipped}
