"""Tests for the statistics helpers (scripts/05 and scripts/06)."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


an = _load("05_analyze_and_plot")
st = _load("06_stratified")


def test_bh_matches_hand_calculation():
    q = an.bh(np.array([0.01, 0.04, 0.03, 0.20]))
    assert np.allclose(q, [0.04, 0.0533333, 0.0533333, 0.20])


def test_variable_cols_applies_prevalence_and_minor_count_rules():
    df = pd.DataFrame({
        "common": [1] * 19 + [0],          # 95% prevalence -> excluded
        "rare": [1] + [0] * 19,            # 5% prevalence -> excluded
        "ok": [1] * 8 + [0] * 12,          # 40% -> kept
    })
    assert an.variable_cols(df) == ["ok"]


def test_thin_keeps_one_per_st_country_and_all_untypeable():
    iso = pd.DataFrame({
        "ST": ["131", "131", "131", "10", "NT", "NT"],
        "country": ["India", "India", "Pakistan", "India", "India", "India"],
    }, index=list("abcdef"))
    assert sorted(an.thin(iso)) == ["a", "c", "d", "e", "f"]


def test_fisher_row_counts_and_direction():
    x = pd.Series([1] * 10 + [0] * 10)
    y = pd.Series([1] * 8 + [0] * 2 + [1] * 2 + [0] * 8)
    r = an.fisher_row(x, y)
    assert (r["a_both"], r["b_gene_only"], r["c_class_only"], r["d_neither"]) == (8, 2, 2, 8)
    assert r["odds_ratio"] > 1 and r["ci_low"] < r["odds_ratio"] < r["ci_high"]


def test_cmh_single_stratum_equals_pooled_table():
    x = np.array([1] * 30 + [0] * 30)
    y = np.array([1] * 20 + [0] * 10 + [1] * 8 + [0] * 22)
    r = st.cmh(x, y, np.array(["a"] * 60))
    assert np.isclose(r["or_MH"], 20 * 22 / (10 * 8))
    chi = stats.chi2_contingency([[20, 10], [8, 22]], correction=False)[0] * 59 / 60
    num = 20 - 30 * 28 / 60
    assert np.isclose(r["p"], stats.chi2.sf((abs(num) - 0.5) ** 2 / (num**2 / chi), 1))


def test_cmh_ignores_associations_that_exist_only_between_strata():
    # gene and class both present in all of ST a and absent in all of ST b
    x = np.r_[np.ones(20), np.zeros(20)]
    r = st.cmh(x, x.copy(), np.array(["a"] * 20 + ["b"] * 20))
    assert r["informative_STs"] == 0 and np.isnan(r["p"])
