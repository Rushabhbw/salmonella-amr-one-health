"""Tests for workflow/scripts/09_host_contrasts.py (run from the repository root: pytest)."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "09_host_contrasts.py"
spec = importlib.util.spec_from_file_location("host_contrasts", SCRIPT)
hc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hc)

# A confounded example with NO host effect inside either serotype:
#   serotype A: 75% outcome in both hosts (80 clinical, 20 non-clinical); serotype B: 20% in both (20 clinical, 80 non-clinical)
CONF = np.array([[60, 20, 15, 5],     # stratum A: a, b, c, d
                 [4, 16, 16, 64]])    # stratum B


def test_mantel_haenszel_removes_pure_confounding():
    crude = hc.mh_or(CONF.sum(axis=0, keepdims=True))
    assert abs(float(crude) - (64 / 36) / (31 / 69)) < 1e-9 and float(crude) > 3.5          # crude OR is about 3.96
    assert abs(float(hc.mh_or(CONF)) - 1.0) < 1e-9                                          # stratified OR is exactly 1


def test_mantel_haenszel_hand_calculation():
    c = np.array([[10, 40, 20, 130], [5, 15, 12, 38]], dtype=float)
    num = 10 * 130 / 200 + 5 * 38 / 70
    den = 40 * 20 / 200 + 15 * 12 / 70
    assert abs(float(hc.mh_or(c)) - num / den) < 1e-9


def test_zero_cells_use_a_continuity_correction_and_no_overlap_gives_nan():
    c = np.array([[5, 0, 3, 7]], dtype=float)                                             # b = 0: odds ratio would be infinite
    assert np.isfinite(float(hc.mh_or(c))) and float(hc.mh_or(c)) > 1
    assert np.isinf(float(hc.mh_or(c, correct=False)))                                      # bootstrap version stays raw
    assert float(hc.mh_or(np.array([[0, 5, 3, 7]], dtype=float), correct=False)) == 0.0   # no clinical carrier: odds ratio 0
    only_clinical = np.array([[5, 5, 0, 0]], dtype=float)                                  # no non-clinical isolates at all
    assert np.isnan(float(hc.mh_or(only_clinical)))
    f, n, sup = hc.standardised_shares(only_clinical)
    assert np.isnan(f) and sup == 0


def test_standardised_share_matches_the_clinical_serotype_mix():
    f, n, sup = hc.standardised_shares(CONF)
    assert abs(f - 0.64) < 1e-9 and abs(n - (0.8 * 0.75 + 0.2 * 0.2)) < 1e-9 and sup == 100   # no difference once the mix is matched
    # a stratum without non-clinical isolates is outside the common support
    c = np.vstack([CONF, [[30, 10, 0, 0]]])
    f2, n2, sup2 = hc.standardised_shares(c)
    assert sup2 == 100 and abs(f2 - f) < 1e-9


def make_isolates(seed=0, scale=1):
    """Isolate-level version of CONF (exact cell counts, shuffled outcomes), so the stratified odds ratio is exactly 1."""
    rng = np.random.default_rng(seed)
    rows, gid = [], 0
    for stratum, (a, b, c, d) in zip(("A", "B"), CONF * scale):
        for clin, n_r, n_s in ((1, a, b), (0, c, d)):
            y = rng.permutation(np.array([1.0] * int(n_r) + [0.0] * int(n_s)))
            for v in y:
                rows.append({"serotype": stratum, "clin": clin, "y": float(v), "group": gid // 4})
                gid += 1
    return pd.DataFrame(rows)


def test_bootstrap_ci_excludes_one_for_crude_but_not_for_adjusted_and_is_reproducible():
    d = make_isolates()
    out = pd.DataFrame({"R:test": d["y"]})
    kinds = {"R:test": "drug"}
    flag = d["clin"].to_numpy()
    group = d["group"].to_numpy()
    strata = pd.factorize(d["serotype"])[0]
    allm = np.ones(len(d), dtype=bool)
    crude = hc.run_analysis("crude", out, kinds, flag, np.zeros(len(d), dtype=int), group, allm, 300, fisher=True).iloc[0]
    adj = hc.run_analysis("serotype", out, kinds, flag, strata, group, allm, 300).iloc[0]
    assert crude["or_lo"] > 1                                                                # crude: clearly "different"
    assert adj["or_lo"] < 1 < adj["or_hi"]                                                  # adjusted: no evidence of a host effect
    assert crude["p_fisher"] < 0.001
    assert abs(adj["std_diff"]) < 0.1
    again = hc.run_analysis("serotype", out, kinds, flag, strata, group, allm, 300).iloc[0]
    assert again["or_lo"] == adj["or_lo"] and again["or_hi"] == adj["or_hi"]               # same seed, same interval


def make_files(tmp_path, n_el=3):
    rng = np.random.default_rng(1)
    rows = []
    for i in range(700):
        clin = i < 100
        proj = "PRJC" if clin else f"PRJ{i % 3}"
        sero = "A" if rng.random() < (0.8 if clin else 0.3) else "B"
        p = 0.7 if sero == "A" else 0.2
        y = float(rng.random() < p)
        rows.append({"isolate": f"I{i}", "assembly": f"GCA_{i}.1", "in_primary_set": True, "host_group": "clinical" if clin else "non_clinical",
                     "cluster_group": f"G{i // 3}", "serotype": sero, "bioproject": proj, "collection_year": 2014 if (i % 2 == 0) else 2008,
                     "y_tetracycline": y, "y_ampicillin": float(rng.random() < 0.3), "y_ceftriaxone": float(rng.random() < 0.1),
                     "y_ciprofloxacin": 0.0, "tet(A)": int(y == 1 and rng.random() < 0.9), "blaTEM-1": int(rng.random() < 0.3),
                     "sul2": int(sero == "A")})
    df = pd.DataFrame(rows)
    meta = df.drop(columns=["tet(A)", "blaTEM-1", "sul2"])
    feats = df[["isolate", "assembly", "in_primary_set", "host_group", "cluster_group", "tet(A)", "blaTEM-1", "sul2"]]
    meta.to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    feats.to_csv(tmp_path / "f.tsv", sep="\t", index=False)


def test_negative_control_projects_and_end_to_end(tmp_path):
    make_files(tmp_path)
    code = hc.main(["--metadata", str(tmp_path / "m.tsv"), "--features", str(tmp_path / "f.tsv"), "--out-dir", str(tmp_path),
                    "--report", str(tmp_path / "r.md"), "--n-boot", "80", "--min-element-isolates", "20", "--min-project", "100"])
    assert code == 0
    res = pd.read_csv(tmp_path / "host_contrasts.tsv", sep="\t")
    assert set(res["analysis"]) == {"crude", "serotype", "serotype+era"}
    assert {"R:tetracycline", "tet(A)", "sul2"} <= set(res["outcome"])
    neg = pd.read_csv(tmp_path / "host_negative_controls.tsv", sep="\t")
    assert set(neg["project"]) == {"PRJ0", "PRJ1", "PRJ2"}                                 # clinical project is never a control
    text = (tmp_path / "r.md").read_text(encoding="utf-8")
    assert "Host cannot be separated from study" in text and "Yardstick" in text
    # FDR is only computed for the crude element tests
    crude_el = res[(res.analysis == "crude") & (res.kind == "element")]
    assert crude_el["fdr_crude"].notna().all() and res[res.analysis == "serotype"]["fdr_crude"].isna().all()


def test_bootstrap_standard_error_matches_the_analytic_variance():
    """Robins-Breslow-Greenland variance of the log Mantel-Haenszel odds ratio, as an independent check of the bootstrap."""
    rng = np.random.default_rng(3)
    c = np.array([[300, 100, 120, 380], [60, 140, 90, 310], [40, 60, 70, 130]], dtype=float)     # unbalanced, OR not 1
    rows, gid = [], 0
    for si, (a, b, cc, d) in enumerate(c):
        for flag, n_r, n_s in ((1, a, b), (0, cc, d)):
            for v in rng.permutation(np.array([1.0] * int(n_r) + [0.0] * int(n_s))):
                rows.append((si, flag, v, gid // 4)); gid += 1
    df = pd.DataFrame(rows, columns=["s", "flag", "y", "g"])
    arr = hc.group_stratum_counts(df.y.to_numpy(), df.flag.to_numpy(), df.s.to_numpy(), df.g.to_numpy(), df.g.max() + 1, 3)
    tot = arr.sum(axis=0)
    a_, b_, c_, d_ = tot[:, 0], tot[:, 1], tot[:, 2], tot[:, 3]
    n = a_ + b_ + c_ + d_
    R, S = (a_ * d_ / n).sum(), (b_ * c_ / n).sum()
    P, Q = (a_ + d_) / n, (b_ + c_) / n
    se = np.sqrt(((P * a_ * d_ / n).sum()) / (2 * R * R) + ((P * b_ * c_ + Q * a_ * d_) / n).sum() / (2 * R * S) + ((Q * b_ * c_ / n).sum()) / (2 * S * S))
    w = hc.bootstrap_weights(np.arange(len(arr)), len(arr), 1500, 11)
    boot = np.log(hc.mh_or(np.tensordot(w, arr, axes=([1], [0]))))
    assert 0.85 < np.std(boot, ddof=1) / se < 1.15


def test_rare_elements_are_not_analysed_and_zero_resamples_are_kept():
    d = make_isolates()
    rare = np.zeros(len(d)); rare[:3] = 1                                                    # 3 carriers only
    common = d["y"].to_numpy()
    out = pd.DataFrame({"rareX": rare, "common": common})
    kinds = {"rareX": "element", "common": "element"}
    res = hc.run_analysis("serotype", out, kinds, d["clin"].to_numpy(), pd.factorize(d["serotype"])[0], d["group"].to_numpy(),
                          np.ones(len(d), dtype=bool), 100).set_index("outcome")
    assert bool(res.loc["rareX", "too_few_carriers"]) and np.isnan(res.loc["rareX", "or"])
    assert not bool(res.loc["common", "too_few_carriers"]) and np.isfinite(res.loc["common", "or"])
    lo, hi = hc.pct_or(np.array([0.0] * 5 + list(np.linspace(1, 3, 95)) + [np.inf] * 3))
    assert lo == 0.0 and hi < np.inf or hi == np.inf                                        # zeros and infinities are not dropped
    assert hc.f2(np.inf) == ">100" and hc.f2(0.0) == "0.00"

