"""Reproducibility and leakage tests.

These check the properties the manuscript relies on when it claims the experiment is
reproducible and leakage-free. They need the cached cohorts in data/processed/, so
they skip (rather than fail) when the data has not been built.
"""
from __future__ import annotations

import glob
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.data.microbiomehd import Cohort
from src.evaluation.loco import run_loco
from src.models.zoo import ALL_MODELS, STOCHASTIC_MODELS, seeds_for, build_pipeline
from src.preprocessing.transforms import (PrevalenceFilter, CLRTransform, LogTransform,
                                          VarianceTopK)
from src.training.runner import PROCESSED, load_task_cohorts

HAVE_DATA = bool(glob.glob(os.path.join(PROCESSED, "*.npz")))
needs_data = pytest.mark.skipif(not HAVE_DATA, reason="run scripts/build_datasets.py first")


def test_processed_path_resolves_to_a_real_directory():
    """Fail loudly if PROCESSED points somewhere that does not exist.

    Every data-dependent test below skips when no cached cohort is found. That is the
    right behaviour for a fresh checkout, but it also means a bug in how PROCESSED is
    derived turns thirteen real tests into thirteen silent skips - which is exactly what
    happened once in this project's history, when a path was rebased one directory too
    high. This test is not skippable, so a path bug fails rather than hides.
    """
    assert os.path.isdir(PROCESSED), (
        f"PROCESSED={PROCESSED!r} is not a directory. The data-dependent tests would "
        f"all skip. Check ROOT in src/training/runner.py, or set LOCO_ROOT.")


@needs_data
def test_cohorts_load_and_are_well_formed():
    cohorts = load_task_cohorts("crc_16s")
    assert len(cohorts) >= 3
    feats = cohorts[0].features
    for c in cohorts:
        assert c.X.shape[0] == len(c.y) == len(c.sample_ids)
        assert c.X.shape[1] == len(feats)
        assert c.features == feats, "cohorts of one task must share a feature space"
        assert set(np.unique(c.y)) == {0, 1}
        assert np.all(np.isfinite(c.X))
        assert np.all(c.X >= 0), "relative abundances must be non-negative"


@needs_data
def test_no_sample_appears_in_two_cohorts():
    """Cohort-level splitting is only meaningful if cohorts are disjoint."""
    for task in ("crc_16s", "ob_16s", "wirbel_crc_species"):
        cohorts = load_task_cohorts(task)
        if len(cohorts) < 2:
            continue
        seen = set()
        for c in cohorts:
            ids = {f"{c.name}:{s}" for s in c.sample_ids}
            raw = set(c.sample_ids)
            assert not (raw & seen), f"sample id reused across cohorts in {task}"
            seen |= raw
            assert len(ids) == len(c.sample_ids), "duplicate sample ids within a cohort"


@needs_data
@pytest.mark.parametrize("model", [m for m in ALL_MODELS if m not in STOCHASTIC_MODELS])
def test_deterministic_models_are_seed_invariant(model):
    """Justifies running only one seed for non-stochastic families."""
    cohorts = load_task_cohorts("crc_16s")
    a = [r.auroc for r in run_loco(cohorts, model, nested=False, seed=0,
                                   store_predictions=False)[0]]
    b = [r.auroc for r in run_loco(cohorts, model, nested=False, seed=11,
                                   store_predictions=False)[0]]
    assert a == b, f"{model} changed with the seed; it must be in STOCHASTIC_MODELS"


@needs_data
@pytest.mark.parametrize("model", sorted(STOCHASTIC_MODELS))
def test_stochastic_model_does_vary_with_seed(model):
    """Every family declared stochastic must actually depend on the seed.

    This guards the claim in the other direction: a family listed in
    STOCHASTIC_MODELS that is in fact deterministic would have its seeds run for
    nothing, and the manuscript's "mean +/- SD over seeds" would be a fiction.
    """
    cohorts = load_task_cohorts("crc_16s")
    a = [r.auroc for r in run_loco(cohorts, model, nested=False, seed=0,
                                   store_predictions=False)[0]]
    b = [r.auroc for r in run_loco(cohorts, model, nested=False, seed=11,
                                   store_predictions=False)[0]]
    assert a != b, f"{model} is declared stochastic but reproduced bitwise across seeds"


@needs_data
def test_materially_stochastic_models_move_more_than_marginal_ones():
    """The seed sensitivity reported in the manuscript, locked against regression.

    Random forest and gradient boosting move by more than 0.02 AUROC on some fold when
    only the seed changes; the saga-solver models move by less than 0.01. The paper
    states both facts, so both are tested.
    """
    cohorts = load_task_cohorts("crc_16s")

    def spread(model: str) -> float:
        runs = [np.array([r.auroc for r in run_loco(cohorts, model, nested=False,
                                                    seed=s, store_predictions=False)[0]])
                for s in (0, 1, 2, 11)]
        a = np.vstack(runs)
        return float(np.max(a.max(axis=0) - a.min(axis=0)))

    for m in ("random_forest", "gradient_boost"):
        assert spread(m) > 0.02, f"{m} was expected to be materially seed-sensitive"
    for m in ("logreg_l1", "elasticnet"):
        assert spread(m) < 0.01, f"{m} was expected to be only marginally seed-sensitive"


@needs_data
def test_loco_is_exactly_repeatable():
    cohorts = load_task_cohorts("cdi_16s")
    a = [r.auroc for r in run_loco(cohorts, "logreg_l2", nested=False, seed=0,
                                   store_predictions=False)[0]]
    b = [r.auroc for r in run_loco(cohorts, "logreg_l2", nested=False, seed=0,
                                   store_predictions=False)[0]]
    assert a == b


@needs_data
def test_held_out_cohort_is_absent_from_training():
    """The engine must never place the evaluated cohort in the training matrix."""
    cohorts = load_task_cohorts("cdi_16s")
    res, _ = run_loco(cohorts, "logreg_l2", nested=False, seed=0, store_predictions=False)
    by_name = {c.name: c for c in cohorts}
    total = sum(c.n for c in cohorts)
    for r in res:
        assert r.n == by_name[r.held_out].n
        assert r.n_train_samples == total - by_name[r.held_out].n
        assert r.n_train_cohorts == len(cohorts) - 1


def test_preprocessing_is_fitted_on_training_data_only():
    """A filter fitted on train must not change when unseen test rows are different."""
    rng = np.random.default_rng(0)
    Xtr = rng.random((50, 20)) * 1e-3
    f = PrevalenceFilter(min_prevalence=0.5, min_abundance=1e-4).fit(Xtr)
    support = f.support_.copy()
    Xte = rng.random((10, 20))              # very different test block
    f.transform(Xte)
    assert np.array_equal(support, f.support_), "transform must not refit"


def test_row_wise_transforms_cannot_leak():
    """CLR and log act per sample, so a row's output cannot depend on other rows."""
    rng = np.random.default_rng(1)
    X = rng.random((6, 10))
    for T in (CLRTransform(), LogTransform()):
        full = T.fit(X).transform(X)
        single = T.fit(X[:1]).transform(X[:1])
        assert np.allclose(full[0], single[0])


def test_pipeline_contains_all_fitted_steps():
    """Every step with fitted state must sit inside the pipeline that gets cloned."""
    pipe = build_pipeline("logreg_l2")
    names = [n for n, _ in pipe.steps]
    assert names == ["filter", "topk", "transform", "scale", "clf"]


def test_nested_selection_accepts_the_variance_argument():
    """run_loco(nested=True) must forward top_k_variance to the inner selection.

    It did not: the keyword was threaded into run_loco and into build_pipeline but the
    inner-selection signature was left alone, so every nested experiment died with a
    TypeError the moment the argument existed. The tests at the time all used
    nested=False and passed. This exercises the path that broke.
    """
    rng = np.random.default_rng(3)
    cohorts = []
    for i in range(3):
        n = 40
        X = rng.random((n, 30)) + i * 0.05
        y = (rng.random(n) < 0.5).astype(int)
        cohorts.append(Cohort(name=f"c{i}", task="t", X=X, y=y,
                              features=[f"f{j}" for j in range(X.shape[1])],
                              sample_ids=[f"s{i}_{k}" for k in range(n)],
                              depth=np.full(n, 1000.0)))
    res, _ = run_loco(cohorts, "logreg_l2", transform="none", seed=0, nested=True,
                      min_prevalence=0.0, store_predictions=False, top_k_variance=10)
    assert len(res) == 3


def test_variance_selection_is_inert_by_default():
    """The microbiome pipelines must be unchanged by the transcriptomic addition.

    VarianceTopK sits in every pipeline but selects nothing unless k is given, so the
    published 16S and shotgun results are produced by the same computation as before.
    """
    rng = np.random.default_rng(0)
    X = rng.random((30, 40))
    sel = VarianceTopK(None).fit(X)
    assert sel.idx_.size == 40
    assert np.array_equal(sel.transform(X), X)


def test_variance_selection_sees_only_training_rows():
    """The feature ranking must come from the rows it was fitted on, not the test rows.

    This is the cohort-leakage guard for the transcriptomic corpus: if the selector
    were fitted on everything, the held-out cohort would help choose the features.
    """
    rng = np.random.default_rng(1)
    train = rng.normal(size=(40, 20))
    train[:, 3] *= 30                      # high variance in train only
    test = rng.normal(size=(40, 20))
    test[:, 7] *= 30                       # high variance in test only
    sel = VarianceTopK(2).fit(train)
    assert 3 in sel.idx_
    assert 7 not in sel.idx_


def test_seeds_for_restricts_only_deterministic_models():
    assert seeds_for("random_forest", [0, 1, 2]) == [0, 1, 2]
    assert seeds_for("gradient_boost", [0, 1, 2]) == [0, 1, 2]
    assert seeds_for("logreg_l2", [0, 1, 2]) == [0]


if __name__ == "__main__":
    sys.exit(pytest.main([os.path.abspath(__file__), "-q"]))


def test_simulator_effect_distributions_are_variance_matched():
    """All three between-cohort effect shapes must have (approximately) unit variance.

    The misspecification arms in E4 exist to show whether interval coverage depends on the
    SHAPE of the between-cohort distribution. That comparison is only meaningful if the
    spread is held fixed, so a drift in variance here would silently turn a shape
    experiment into a magnitude experiment.
    """
    from src.simulation.generator import CohortSimulator, SimConfig
    for kind, lo, hi in (("normal", 0.97, 1.03), ("t3", 0.85, 1.15), ("mixture", 0.97, 1.03)):
        sim = CohortSimulator(SimConfig(effect_dist=kind, seed=0))
        v = sim._draw_effects(np.random.default_rng(1), 200_000)
        assert lo < float(v.var()) < hi, f"{kind}: variance {v.var():.4f} outside [{lo}, {hi}]"
        assert abs(float(v.mean())) < 0.02, f"{kind}: mean {v.mean():.4f} not centred"


def test_simulator_rejects_unknown_effect_distribution():
    from src.simulation.generator import CohortSimulator, SimConfig
    sim = CohortSimulator(SimConfig(effect_dist="not_a_distribution", seed=0))
    with pytest.raises(ValueError, match="unknown effect_dist"):
        sim._draw_effects(np.random.default_rng(0), 10)


def test_series_identity_is_not_carried_by_colour_alone():
    """Every categorical slot must have a matching marker and line style.

    Two palette entries (#0072B2 blue and #8C6D1F olive) are only 0.014 apart in relative
    luminance, so they merge when the article is printed in black and white. That is
    acceptable only because every multi-series plot also varies marker and line style, so
    identity never rests on colour alone. Adding a seventh colour without a seventh marker
    and line style would silently break that, and the figures would stop being
    greyscale-readable, so the three lists are pinned to the same length here.
    """
    from src.visualization.figures import PALETTE, MARKERS, LINESTYLES
    assert len(PALETTE) == len(MARKERS) == len(LINESTYLES), (
        f"palette {len(PALETTE)}, markers {len(MARKERS)}, linestyles {len(LINESTYLES)} "
        f"must match so colour is never the only encoding")
    assert len(set(PALETTE)) == len(PALETTE), "duplicate colour in the palette"
    assert len(set(MARKERS)) == len(MARKERS), "duplicate marker"
    assert len(set(map(str, LINESTYLES))) == len(LINESTYLES), "duplicate line style"


# --------------------------------------------------------------------------- #
# AUROC-level simulator (E11)
# --------------------------------------------------------------------------- #
def test_auroc_target_simulator_hits_the_requested_auroc():
    """The whole point of this generator is that theta_g is set, not hoped for."""
    from src.simulation.generator import AurocTargetSimulator, AurocSimConfig
    from src.evaluation.metrics import auroc
    for target in (0.60, 0.75, 0.90):
        sim = AurocTargetSimulator(AurocSimConfig(auroc_mean=target, auroc_sd=0.0, seed=3))
        co, lat = sim.draw_cohort(60000, "t")
        realised = auroc(co.y, co.X @ sim.u)
        assert abs(realised - target) < 0.01, (target, realised)
        assert abs(lat["theta_g"] - target) < 1e-9


def test_auroc_target_shapes_are_matched_in_mean_but_differ_in_kurtosis():
    """Matched first two moments, different shape - otherwise the arm is confounded."""
    import numpy as np
    from scipy import stats
    from src.simulation.generator import AurocTargetSimulator, AurocSimConfig
    out = {}
    for dist in ("normal", "t3", "mixture"):
        sim = AurocTargetSimulator(AurocSimConfig(auroc_dist=dist, auroc_mean=0.75,
                                                  auroc_sd=0.08, seed=11))
        rng = np.random.default_rng(11)
        th = np.array([sim._draw_theta(rng) for _ in range(20000)])
        out[dist] = (th.mean(), th.std(ddof=1), stats.kurtosis(th, fisher=False))
    means = [v[0] for v in out.values()]
    assert max(means) - min(means) < 0.005, out
    # and the shapes must actually differ, or the misspecification arm tests nothing
    assert out["t3"][2] > 4.5, out
    assert out["mixture"][2] < 2.8, out
    assert 2.8 < out["normal"][2] < 3.2, out


def test_auroc_target_rejects_unknown_distribution():
    import numpy as np
    import pytest
    from src.simulation.generator import AurocTargetSimulator, AurocSimConfig
    sim = AurocTargetSimulator(AurocSimConfig(auroc_dist="lognormal"))
    with pytest.raises(ValueError):
        sim._draw_theta(np.random.default_rng(0))


def test_separation_for_auroc_is_the_binormal_inverse():
    """d = sqrt(2) Phi^-1(theta) is the identity the construction rests on."""
    import numpy as np
    from scipy import stats
    from src.simulation.generator import AurocTargetSimulator
    for theta in (0.55, 0.7, 0.85, 0.95):
        d = AurocTargetSimulator.separation_for_auroc(theta)
        assert abs(stats.norm.cdf(d / np.sqrt(2.0)) - theta) < 1e-12


# --------------------------------------------------------------------------- #
# Component search (E12)
# --------------------------------------------------------------------------- #
def test_hksj_switch_is_inert_under_paule_mandel():
    """Confirms algebraically what E12 observes in all 8 pairs: HKSJ changes nothing.

    If this ever fails, the claim in section 3.4 that the eight pairs are identical is
    no longer safe and the table must be re-read, not the test relaxed.
    """
    import numpy as np
    from src.statistics.intervals import ncpi_variant
    rng = np.random.default_rng(0)
    for _ in range(25):
        k = int(rng.integers(3, 10))
        theta = rng.uniform(0.5, 0.95, k)
        s2 = rng.uniform(1e-4, 5e-3, k)
        for noise in (True, False):
            for s2new in (True, False):
                a = ncpi_variant(theta, s2, hksj=True, noise_separated=noise,
                                 include_s2_new=s2new, method="paule_mandel")
                b = ncpi_variant(theta, s2, hksj=False, noise_separated=noise,
                                 include_s2_new=s2new, method="paule_mandel")
                assert abs(a.width - b.width) < 1e-12
                assert abs(a.lower - b.lower) < 1e-12


def test_component_search_covers_all_sixteen_combinations():
    from experiments.e12_component_search import _combos
    labels = [lab for _bits, lab in _combos()]
    assert len(labels) == 16 and len(set(labels)) == 16
    assert "none" in labels and "noise+hksj+s2new+delta" in labels


def test_power_figure_uses_the_measured_tau_not_a_round_one():
    """Figure 9 must illustrate the tau_d E6 measured, not an illustrative grid level.

    It hard-coded 0.0219. When the power analysis was recomputed at full precision the
    measured value became 0.0178, the nearest grid point to the stale literal was the
    illustrative 0.02, and the figure drew that while its title called it "the measured
    tau_d" - contradicting the section it exists to illustrate. Both the figure and the
    claim audit now derive it as "the level that is not round"; this pins them together,
    because duplicated logic in two modules is what drifts.
    """
    import pandas as pd

    from src.training.runner import results_dir

    grid = pd.read_csv(os.path.join(results_dir(), "e6_power_grid.csv"))
    known = {0.02, 0.05, 0.10}
    cand = sorted({round(float(t), 6) for t in grid["tau_d"].unique()} - known)
    assert len(cand) == 1, f"cannot identify a single measured tau_d among {cand}"

    src = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                            "src", "visualization", "figures.py"), encoding="utf-8").read()
    body = src.split("def fig_power(")[1].split("\ndef ")[0]
    # Comments are stripped first: the function explains the old bug and names the stale
    # literal, which is documentation, not a hard-coded value.
    code_only = "\n".join(ln.split("#")[0] for ln in body.splitlines())
    assert "0.0219" not in code_only, "fig_power has a hard-coded tau_d again"
    assert "known = {0.02, 0.05, 0.10}" in body, (
        "fig_power no longer derives tau_d from the grid")


# --------------------------------------------------------------------------- #
# Non-estimable quantities must not be coded as zero
# --------------------------------------------------------------------------- #
def test_non_estimable_deployment_delta_is_nan_not_zero():
    """K < 4 has no one-step extrapolation, and "no estimate" is not "zero".

    Writing 0 there put four fabricated zeros into E8's twelve rows; the median over all
    twelve was 0.00298 while the median over the estimable eight - the figure section 3.8
    reports - is +0.0118. The E12 component-D arm was therefore tested at a quarter of the
    shift the study itself measures.
    """
    import numpy as np

    from src.evaluation.loco import estimate_deployment_delta
    from src.training.runner import load_task_cohorts
    cohorts = load_task_cohorts("cdi_16s")[:3]
    out = estimate_deployment_delta(cohorts, "logreg_l2", transform="log", seed=0)
    assert np.isnan(out["delta"])
    assert "not estimable" in str(out["note"])


def test_e8_result_file_marks_non_estimable_rows_rather_than_zeroing_them():
    import numpy as np
    import pandas as pd

    from src.training.runner import results_dir
    p = os.path.join(results_dir(), "e8_deployment_delta.csv")
    if not os.path.exists(p):
        pytest.skip("E8 has not been run")
    d = pd.read_csv(p)
    bad = d[d["note"].notna() & d["delta"].notna()]
    assert len(bad) == 0, f"rows marked non-estimable still carry a delta: {bad}"
    assert d["delta"].notna().sum() >= 1


def test_e12_summary_excludes_the_degenerate_baseline():
    """The prevalence baseline is covered by construction and must not be summarised.

    Its interval has width 0 at exactly 0.5 and its realised AUROC is exactly 0.5, so it
    is counted as covered under every procedure. Twenty-four such rows in a 576-row
    denominator inflated every coverage in Table 11 and deflated every width, while
    Table 3 had always excluded them - so the two tables were not comparable.
    """
    import pandas as pd

    from src.training.runner import results_dir
    raw = os.path.join(results_dir(), "e12_component_search.csv")
    summ = os.path.join(results_dir(), "e12_summary.csv")
    if not (os.path.exists(raw) and os.path.exists(summ)):
        pytest.skip("E12 has not been run")
    r, s = pd.read_csv(raw), pd.read_csv(summ)
    n_non_prev = len(r[(r.model != "prevalence") & (r.family != "delta_sensitivity")])
    per_proc = n_non_prev / r[r.family != "delta_sensitivity"].procedure.nunique()
    assert set(s.n_evaluations) == {int(per_proc)}
    e3 = os.path.join(results_dir(), "e3_coverage_summary.csv")
    if os.path.exists(e3):
        assert int(pd.read_csv(e3).n_evaluations.iloc[0]) == int(per_proc)


def test_e6_design_reports_both_tests():
    """The MDE must be attributable to a test, and to both of the tests reported.

    The published table carried `test = random_effects_hksj` in the result file and named
    no test in the manuscript - while the same section shows that test never reaches its
    nominal level, and the significance count quoted beside it comes from the paired t.
    """
    import pandas as pd

    from src.training.runner import results_dir
    p = os.path.join(results_dir(), "e6_design.csv")
    if not os.path.exists(p):
        pytest.skip("E6 has not been run")
    d = pd.read_csv(p)
    assert E6_TESTS <= set(d["test"].dropna().unique())


def test_e15_holds_the_task_fixed_while_varying_the_cohort_count():
    """The de-confounded trend must have more than one K' inside a single task.

    The section 3.3 trend table has exactly one task per cohort-count column, so it cannot
    separate cohort count from task. E15 exists to supply a comparison that can, and it
    only does so if some task spans several K'.
    """
    import pandas as pd

    from src.training.runner import results_dir
    p = os.path.join(results_dir(), "e15_within_task_summary.csv")
    if not os.path.exists(p):
        pytest.skip("E15 has not been run")
    d = pd.read_csv(p)
    spans = d.groupby("task").k_used.nunique()
    assert spans.max() >= 3, f"no task spans three cohort counts: {spans.to_dict()}"


def test_the_claim_audit_fails_when_a_results_subsection_has_no_claim():
    """The gap that let the stale 3.7 triple survive was structural, not arithmetic.

    `CLAIMS` is a hand-maintained allowlist, so a printed number with no entry is not
    verified, it is unexamined - and the script happily reported 111/111 while three
    figures in 3.7 were wrong by a factor of two. Per-number coverage cannot be decided
    automatically; per-section coverage can, and this pins that it is enforced.
    """
    import subprocess

    code_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    script = os.path.join(code_dir, "scripts", "audit_claims.py")
    src = open(script).read()
    assert 'UNAUDITED SECTIONS' in src, "the structural gate was removed"

    patched = src.replace('("3.11:', '("XX11:')
    assert patched != src, "3.11 claims renamed; update this test"
    tmp = os.path.join(code_dir, "scripts", "_audit_claims_gatetest.py")
    try:
        with open(tmp, "w") as fh:
            fh.write(patched)
        r = subprocess.run([sys.executable, tmp, "--strict"],
                           capture_output=True, text=True, timeout=300)
        assert r.returncode == 1, "an unaudited Results subsection did not fail --strict"
        assert "3.11" in r.stdout
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


#: The three arms of the 3.6 design table. The third was added at review 3 (F3.2): the
#: same random-effects test with the raw Knapp-Hartung standard error instead of
#: max(raw, se_mu), which isolates the ad hoc variance floor.
E6_TESTS = {"paired_t", "random_effects_hksj", "random_effects_kh_unfloored"}


def test_e6_design_names_a_test_on_every_row_and_never_duplicates_one():
    import pandas as pd
    from src.training.runner import results_dir
    d = pd.read_csv(os.path.join(results_dir(), "e6_design.csv"))
    assert d.test.notna().all()
    assert set(d.test) == E6_TESTS
    mde = d[d.k.notna() & d.mu_d.isna()]
    assert not mde.duplicated(subset=["tau_d", "k", "test"]).any()
    # Every arm must cover the same grid, or the rows of the 3.6 table would not be
    # comparable and `.iloc[0]` would silently pick whichever happened to be present.
    by_test = mde.groupby("test").apply(lambda g: sorted(zip(g.tau_d, g.k)),
                                        include_groups=False)
    assert all(by_test.iloc[i] == by_test.iloc[0] for i in range(len(by_test)))
