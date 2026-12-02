#!/usr/bin/env python3
"""
09_host_contrasts.py

Do human clinical isolates differ from non-clinical isolates (food, animal, environment) in antibiotic resistance and in
resistance elements, and how much of any difference survives accounting for serotype and for time?

Outcomes: resistance to tetracycline, ampicillin, ceftriaxone (label 1 = R, 0 = S) and every resistance element carried by
at least MIN_ELEMENT_ISOLATES isolates of the primary dataset.

Analyses (primary dataset)
  crude          clinical vs non-clinical, no adjustment. Odds ratio (Haldane correction if a cell is empty) and a Fisher
                 exact p-value (anti-conservative: isolates in one SNP-cluster group are not independent), BH-FDR across elements.
  serotype       Mantel-Haenszel odds ratio stratified by serotype, and the difference between the clinical share and the share
                 expected for non-clinical isolates with the SAME serotype mix (standardised difference).
  serotype+era   as above, restricted to isolates collected in ERA, the years of most clinical isolates.
All confidence intervals are cluster bootstraps: whole SNP-cluster groups are resampled. Intervals are taken on the odds-ratio
scale from the raw resampled estimates (no continuity correction inside the bootstrap), so a resample with no clinical carrier
gives an odds ratio of 0 and the interval says so honestly.
Stability rule: an element is only analysed in an analysis if at least MIN_CARRIERS clinical and MIN_CARRIERS non-clinical isolates
carry it within the compared isolates (strata with both groups). Rarer elements gave unstable, sometimes direction-flipping estimates
in a first run and are reported as 'too few carriers'.

Study (BioProject) cannot be adjusted for: almost every clinical isolate comes from a study with no non-clinical isolates.
Instead a NEGATIVE-CONTROL benchmark asks how large the serotype-adjusted differences between ordinary non-clinical
studies are, as a yardstick for the clinical-versus-non-clinical difference.

Reads : data/processed/metadata_curated.tsv, data/processed/features_presence.tsv
Writes: data/processed/host_contrasts.tsv, data/processed/host_negative_controls.tsv, reports/host_analysis_report.md

Run from the repository root:
    python workflow/scripts/09_host_contrasts.py
"""
import argparse
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

DRUGS = ["tetracycline", "ampicillin", "ceftriaxone"]
N_BOOT = 1000
SEED = 42
MIN_ELEMENT_ISOLATES = 30
MIN_CARRIERS = 10
ERA = (2013, 2015)
MIN_PROJECT = 200
ID_COLS = ("isolate", "assembly", "in_primary_set", "host_group", "cluster_group")


# ----------------------------------------------------------------------------- counting
def group_stratum_counts(y, flag, stratum, group, n_groups, n_strata):
    """Counts [a, b, c, d] per (group, stratum):
    a = flag & outcome, b = flag & no outcome, c = not flag & outcome, d = not flag & no outcome. y may contain NaN (skipped)."""
    arr = np.zeros((n_groups, n_strata, 4))
    ok = ~np.isnan(y)
    yy, ff = y[ok].astype(int), flag[ok].astype(int)
    k = np.where(ff == 1, np.where(yy == 1, 0, 1), np.where(yy == 1, 2, 3))
    np.add.at(arr, (group[ok], stratum[ok], k), 1)
    return arr


def mh_or(c, correct=True):
    """Mantel-Haenszel odds ratio (flag vs not flag) from counts (..., S, 4). With correct=True (point estimates) a
    Haldane-Anscombe 0.5 is added to every stratum that has both groups when the estimate would otherwise be 0 or infinite.
    With correct=False (bootstrap resamples) the raw ratio is returned: 0 when there is no flagged carrier, inf when there is
    no unflagged carrier, NaN when no stratum has both groups."""
    c = np.asarray(c, dtype=float)

    def est(x):
        a, b, cc, d = x[..., 0], x[..., 1], x[..., 2], x[..., 3]
        n = a + b + cc + d
        with np.errstate(divide="ignore", invalid="ignore"):
            num = np.where(n > 0, a * d / n, 0.0).sum(-1)
            den = np.where(n > 0, b * cc / n, 0.0).sum(-1)
        return num, den

    num, den = est(c)
    both = (c[..., 0] + c[..., 1] > 0) & (c[..., 2] + c[..., 3] > 0)
    if correct:
        cc = c + 0.5 * both[..., None]
        num2, den2 = est(cc)
        needs = (num == 0) | (den == 0)
        num, den = np.where(needs, num2, num), np.where(needs, den2, den)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = num / den
    out = np.where((num == 0) & (den == 0), np.nan, out)
    return np.where(both.any(-1), out, np.nan)


def standardised_shares(c):
    """Clinical share and the share expected for non-clinical isolates with the clinical isolates' stratum mix
    (strata with both groups only). Returns (clinical_share, expected_non_clinical_share, clinical_isolates_in_support)."""
    c = np.asarray(c, dtype=float)
    a, b, cc, d = c[..., 0], c[..., 1], c[..., 2], c[..., 3]
    nf, nn = a + b, cc + d
    ok = (nf > 0) & (nn > 0)
    w = np.where(ok, nf, 0.0)
    tot = w.sum(-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        p_f = np.where(ok, a / np.where(nf > 0, nf, 1), 0.0)
        p_n = np.where(ok, cc / np.where(nn > 0, nn, 1), 0.0)
        share_f = (w * p_f).sum(-1) / tot
        share_n = (w * p_n).sum(-1) / tot
    return np.where(tot > 0, share_f, np.nan), np.where(tot > 0, share_n, np.nan), tot


def bootstrap_weights(present_groups, n_groups, n_boot, seed):
    rng = np.random.default_rng(seed)
    idx = rng.choice(present_groups, size=(n_boot, len(present_groups)))
    w = np.zeros((n_boot, n_groups))
    for b in range(n_boot):
        w[b] = np.bincount(idx[b], minlength=n_groups)
    return w


def pct_or(v):
    """2.5th and 97.5th percentile on the odds-ratio scale, keeping 0 and inf (no interpolation between them)."""
    v = np.asarray(v, dtype=float)
    v = v[~np.isnan(v)]
    if len(v) < 20:
        return np.nan, np.nan
    return float(np.quantile(v, 0.025, method="lower")), float(np.quantile(v, 0.975, method="higher"))


def pct(v, lo=2.5, hi=97.5):
    v = v[np.isfinite(v)]
    return (float(np.percentile(v, lo)), float(np.percentile(v, hi))) if len(v) > 20 else (np.nan, np.nan)


# ----------------------------------------------------------------------------- one analysis
def run_analysis(name, outcomes, kinds, flag, stratum, group, mask, n_boot, seed=SEED, fisher=False, min_carriers=MIN_CARRIERS):
    """outcomes: DataFrame (one column per outcome, NaN = no label). flag: 0/1 array (clinical). stratum, group: integer codes.
    mask: boolean array of isolates in this analysis."""
    outcomes = outcomes[mask].reset_index(drop=True)
    flag, stratum, group = flag[mask], stratum[mask], group[mask]
    # re-code so unused groups/strata do not take part in the resampling
    g_codes, group = np.unique(group, return_inverse=True)
    s_codes, stratum = np.unique(stratum, return_inverse=True)
    G, S = len(g_codes), len(s_codes)
    W = bootstrap_weights(np.arange(G), G, n_boot, seed)
    rows = []
    for col in outcomes.columns:
        y = outcomes[col].to_numpy(dtype=float)
        arr = group_stratum_counts(y, flag, stratum, group, G, S)
        tot = arr.sum(axis=0)                                   # (S, 4)
        boot = np.tensordot(W, arr, axes=([1], [0]))            # (B, S, 4)
        a, b, c, d = tot.sum(axis=0)
        both = (tot[:, 0] + tot[:, 1] > 0) & (tot[:, 2] + tot[:, 3] > 0)
        carriers_f, carriers_n = float(tot[both, 0].sum()), float(tot[both, 2].sum())      # carriers within the compared isolates
        too_few = kinds[col] == "element" and (carriers_f < min_carriers or carriers_n < min_carriers)
        row = {"outcome": col, "kind": kinds[col], "analysis": name, "n_clinical": int(a + b), "n_non_clinical": int(c + d),
               "clinical_carriers": int(carriers_f), "non_clinical_carriers": int(carriers_n), "too_few_carriers": bool(too_few),
               "clinical_share": a / (a + b) if a + b else np.nan, "non_clinical_share": c / (c + d) if c + d else np.nan,
               "or": np.nan, "or_lo": np.nan, "or_hi": np.nan, "clinical_in_support": 0,
               "expected_non_clinical_share": np.nan, "std_diff": np.nan, "std_diff_lo": np.nan, "std_diff_hi": np.nan,
               "p_fisher": np.nan, "fdr_crude": np.nan}
        if not too_few:
            sf, sn, sup = standardised_shares(tot)
            bf, bn, _ = standardised_shares(boot)
            rd_lo, rd_hi = pct(bf - bn)
            lo, hi = pct_or(mh_or(boot, correct=False))
            row.update({"or": float(mh_or(tot)), "or_lo": lo, "or_hi": hi, "clinical_in_support": int(sup) if np.isfinite(sup) else 0,
                        "expected_non_clinical_share": float(sn), "std_diff": float(sf - sn) if np.isfinite(sf) else np.nan,
                        "std_diff_lo": rd_lo, "std_diff_hi": rd_hi})
        if fisher and not too_few:
            row["p_fisher"] = float(stats.fisher_exact([[a, b], [c, d]])[1]) if (a + b) and (c + d) else np.nan
        rows.append(row)
    res = pd.DataFrame(rows)
    if fisher:
        p = res["p_fisher"].to_numpy()
        ok = np.isfinite(p) & (res["kind"] == "element").to_numpy()
        fdr = np.full(len(p), np.nan)
        if ok.sum():
            fdr[ok] = stats.false_discovery_control(p[ok], method="bh")
        res["fdr_crude"] = fdr
    return res


# ----------------------------------------------------------------------------- negative controls
def project_contrasts(meta, outcomes, kinds, stratum, min_project=MIN_PROJECT):
    """Each large non-clinical BioProject against all other non-clinical isolates, stratified by serotype (point estimates only)."""
    non = (meta["host_group"] == "non_clinical").to_numpy()
    sizes = meta.loc[non, "bioproject"].value_counts()
    rows = []
    for proj in sizes[sizes >= min_project].index:
        flag = (meta["bioproject"] == proj).to_numpy().astype(int)
        sub = np.where(non)[0]
        s_codes, s = np.unique(stratum[sub], return_inverse=True)
        for col in outcomes.columns:
            y = outcomes[col].to_numpy(dtype=float)[sub]
            arr = group_stratum_counts(y, flag[sub], s, np.zeros(len(sub), dtype=int), 1, len(s_codes))
            tot = arr.sum(axis=0)
            sf, sn, _ = standardised_shares(tot)
            rows.append({"project": proj, "n_project": int(sizes[proj]), "outcome": col, "kind": kinds[col],
                         "or": float(mh_or(tot)), "std_diff": float(sf - sn) if np.isfinite(sf) else np.nan})
    return pd.DataFrame(rows)


def log_or_abs(x):
    x = np.asarray(x, dtype=float)
    return np.abs(np.log(x[np.isfinite(x) & (x > 0)]))


# ----------------------------------------------------------------------------- report
def f2(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "NA"
    if isinstance(v, float) and np.isinf(v):
        return ">100"
    return f"{v:.2f}" if abs(v) < 100 else ">100"


def or_ci(r):
    return f"{f2(r['or'])} ({f2(r['or_lo'])}-{f2(r['or_hi'])})"


def pc(v):
    return "NA" if v is None or not np.isfinite(v) else f"{100 * v:.1f}%"


def md_table(df):
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(lines)


def structure_numbers(meta):
    clin = meta["host_group"] == "clinical"
    bp = meta.groupby("bioproject")["host_group"].agg(lambda s: set(s))
    shared_bp = [b for b, v in bp.items() if len(v) == 2]
    sero = meta.groupby("serotype")["host_group"].agg(lambda s: set(s))
    shared_s = [s for s, v in sero.items() if len(v) == 2]
    top_bp = meta[clin]["bioproject"].value_counts()
    return {"n": len(meta), "clinical": int(clin.sum()), "projects": len(bp), "projects_both": len(shared_bp),
            "clin_in_shared_projects": int((clin & meta["bioproject"].isin(shared_bp)).sum()),
            "serotypes": len(sero), "serotypes_both": len(shared_s),
            "clin_in_shared_serotypes": int((clin & meta["serotype"].isin(shared_s)).sum()),
            "top_project": top_bp.index[0], "top_project_n": int(top_bp.iloc[0])}


def write_report(path, meta, res, neg):
    sn = structure_numbers(meta)
    L = ["# Host contrast report: clinical versus non-clinical isolates\n",
         f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M')}  \nScript: `workflow/scripts/09_host_contrasts.py`  \n"
         f"Primary dataset; {N_BOOT} cluster-bootstrap resamples (whole SNP-cluster groups), seed {SEED}.\n"]
    L.append("## 1. What the data can and cannot separate\n")
    L.append(f"- Isolates: {sn['n']} ({sn['clinical']} clinical).\n"
             f"- Studies (BioProjects): {sn['projects']}; only {sn['projects_both']} contain both clinical and non-clinical isolates, "
             f"and only {sn['clin_in_shared_projects']} of the {sn['clinical']} clinical isolates are in them. {sn['top_project_n']} clinical isolates come from {sn['top_project']}, "
             "which has no non-clinical isolates. **Host cannot be separated from study.**\n"
             f"- Serotypes: {sn['serotypes']}; {sn['serotypes_both']} occur in both groups and cover {sn['clin_in_shared_serotypes']} of the {sn['clinical']} clinical isolates, so serotype adjustment is possible.\n"
             f"- Time: most clinical isolates were collected in {ERA[0]}-{ERA[1]}; the 'serotype+era' analysis compares only isolates from those years.\n")
    L.append("## 2. Antibiotic resistance\n")
    rows = []
    for d in DRUGS:
        r = {a: res[(res.outcome == f"R:{d}") & (res.analysis == a)].iloc[0] for a in ("crude", "serotype", "serotype+era")}
        rows.append([d, f"{pc(r['crude']['clinical_share'])} ({r['crude']['n_clinical']})", f"{pc(r['crude']['non_clinical_share'])} ({r['crude']['n_non_clinical']})",
                     or_ci(r["crude"]), or_ci(r["serotype"]),
                     f"{pc(r['serotype']['expected_non_clinical_share'])}; difference {pc(r['serotype']['std_diff'])} ({pc(r['serotype']['std_diff_lo'])} to {pc(r['serotype']['std_diff_hi'])})",
                     or_ci(r["serotype+era"]), f"{r['serotype']['clinical_in_support']} / {r['serotype+era']['clinical_in_support']}"])
    L.append(md_table(pd.DataFrame(rows, columns=["Antibiotic", "Clinical resistant (n)", "Non-clinical resistant (n)", "Crude OR (95% CI)",
                                                  "Serotype-adjusted OR (95% CI)", "Non-clinical share with the clinical serotype mix; difference",
                                                  "Serotype + era OR (95% CI)", "Clinical isolates in common support (serotype / +era)"])) + "\n")
    L.append("OR above 1 means the odds of resistance are higher in clinical isolates. 'Common support' counts clinical isolates that have non-clinical isolates of the same serotype to be compared with.\n")
    L.append("## 3. Resistance elements\n")
    el = res[res.kind == "element"]
    crude = el[el.analysis == "crude"].set_index("outcome")
    ser = el[el.analysis == "serotype"].set_index("outcome")
    era = el[el.analysis == "serotype+era"].set_index("outcome")
    tested = {k: int((~v["too_few_carriers"]).sum()) for k, v in (("crude", crude), ("serotype", ser), ("serotype+era", era))}
    sig = crude[(crude.fdr_crude < 0.05)].index
    excl = lambda t: t[(np.isfinite(t["or_lo"])) & ((t["or_lo"] > 1) | (t["or_hi"] < 1))]
    n_ser, n_era = len(excl(ser)), len(excl(era))
    ratios = []
    for o in sig:
        c, s_ = crude.loc[o, "or"], ser.loc[o, "or"]
        if np.isfinite(c) and np.isfinite(s_) and c > 0 and s_ > 0 and np.log(c) != 0 and np.sign(np.log(c)) == np.sign(np.log(s_)):
            ratios.append(abs(np.log(s_)) / abs(np.log(c)))
    n_flip = int(sum(1 for o in sig if np.isfinite(ser.loc[o, "or"]) and np.isfinite(crude.loc[o, "or"]) and (np.log(ser.loc[o, "or"]) * np.log(crude.loc[o, "or"]) < 0)))
    L.append(f"- Elements present in at least {MIN_ELEMENT_ISOLATES} primary isolates: {len(crude)}. Analysed only if at least {MIN_CARRIERS} clinical and {MIN_CARRIERS} non-clinical isolates carry them within the compared isolates: "
             f"{tested['crude']} (crude), {tested['serotype']} (serotype), {tested['serotype+era']} (serotype + era).\n"
             f"- Crude difference (Fisher exact, BH-FDR < 0.05): {len(sig)} of {tested['crude']} elements. These p-values ignore clonality and are optimistic.\n"
             f"- Serotype-adjusted 95% cluster-bootstrap interval excludes OR = 1: {n_ser} of {tested['serotype']} elements (about {max(1, round(0.05 * tested['serotype']))} expected by chance alone; intervals are not corrected for multiple testing).\n"
             f"- Serotype + era interval excludes 1: {n_era} of {tested['serotype+era']} elements.\n"
             + (f"- Among the {len(sig)} crude-significant elements, the median |log OR| after serotype adjustment is {np.median(ratios):.2f} of the crude value (1 = no change; above 1 = larger after adjustment); "
                f"{n_flip} changed direction.\n" if ratios else ""))
    top = crude.loc[sig].assign(abs_lor=lambda t: np.abs(np.log(t["or"].clip(lower=1e-6)))).sort_values("abs_lor", ascending=False).head(15)
    skipped = crude[crude["too_few_carriers"]]
    if len(top):
        rows = []
        for o in top.index:
            rows.append([o, f"{pc(crude.loc[o, 'clinical_share'])} / {pc(crude.loc[o, 'non_clinical_share'])}", or_ci(crude.loc[o]), or_ci(ser.loc[o]), or_ci(era.loc[o]),
                         f"{f2(crude.loc[o, 'fdr_crude'])}"])
        L.append("Largest crude differences:\n\n" + md_table(pd.DataFrame(rows, columns=["Element", "Clinical / non-clinical carrying", "Crude OR (95% CI)",
                                                                                      "Serotype-adjusted OR (95% CI)", "Serotype + era OR (95% CI)", "Crude FDR"])) + "\n")
    if len(skipped):
        L.append(f"Not analysed (fewer than {MIN_CARRIERS} clinical or non-clinical carriers): {', '.join(skipped.index[:25])}{' ...' if len(skipped) > 25 else ''}\n")
    L.append("## 4. Yardstick: how different are ordinary non-clinical studies?\n")
    L.append(f"Each non-clinical BioProject with at least {MIN_PROJECT} isolates is compared with all other non-clinical isolates, stratified by serotype, exactly like the clinical comparison. "
             "If studies that are all 'non-clinical' differ from one another as much as clinical differs from non-clinical, a clinical difference cannot be attributed to host.\n")
    if len(neg):
        projects = neg.drop_duplicates("project")[["project", "n_project"]]
        rows = []
        for d in DRUGS:
            o = f"R:{d}"
            sub = neg[neg.outcome == o]
            clin = ser.loc[o] if o in ser.index else res[(res.outcome == o) & (res.analysis == "serotype")].iloc[0]
            lc = abs(np.log(clin["or"])) if np.isfinite(clin["or"]) and clin["or"] > 0 else np.nan
            lp = log_or_abs(sub["or"])
            rows.append([d, or_ci(clin), f"{f2(sub['or'].min())} to {f2(sub['or'].max())} (median {f2(sub['or'].median())})",
                         f"{int((lp >= lc).sum())} of {len(lp)}" if np.isfinite(lc) else "NA"])
        L.append(md_table(pd.DataFrame(rows, columns=["Antibiotic", "Clinical vs non-clinical, serotype-adjusted OR", f"Study vs other non-clinical ({len(projects)} studies): OR range",
                                                      "Studies with an effect at least as large as the clinical one"])) + "\n")
        el_neg = neg[neg.kind == "element"]
        clin_abs = log_or_abs(ser["or"])
        el_neg = el_neg[el_neg["outcome"].isin(ser.index[~ser["too_few_carriers"]])]
        rows = [["clinical vs non-clinical", "-", f"{np.median(clin_abs):.2f}", f"{np.percentile(clin_abs, 90):.2f}"]]
        for proj, g in el_neg.groupby("project"):
            a = log_or_abs(g["or"])
            rows.append([f"{proj} vs other non-clinical", int(g["n_project"].iloc[0]), f"{np.median(a):.2f}", f"{np.percentile(a, 90):.2f}"])
        L.append("Typical size of the difference across all tested elements (|log OR|, serotype-adjusted; larger = more different):\n\n"
                 + md_table(pd.DataFrame(rows, columns=["Comparison", "Isolates in the study", "Median |log OR|", "90th percentile"])) + "\n")
    else:
        L.append("No non-clinical study is large enough for this check.\n")
    L.append("## 5. How to read this\n")
    L.append("- Because clinical isolates come almost entirely from studies without non-clinical isolates, any clinical-versus-non-clinical difference is confounded with study, collection and sampling method. "
             "The serotype and era adjustments remove only part of that.\n"
             "- Isolates in one SNP-cluster group are near-identical. The bootstrap resamples whole groups, but the crude Fisher p-values do not, so they overstate the evidence.\n"
             "- Intervals are 95% and not corrected for multiple testing across elements.\n"
             "- Resistance labels are submitter-supplied; element calls come from NCBI's stored results.\n")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(L), encoding="utf-8")


# ----------------------------------------------------------------------------- main
def load(a):
    meta = pd.read_csv(a.metadata, sep="\t", dtype={"collection_year": "Int64"})
    feats = pd.read_csv(a.features, sep="\t").set_index("isolate").loc[meta["isolate"]].reset_index(drop=True)
    prim = meta["in_primary_set"].astype(str).str.lower().eq("true").to_numpy()
    meta = meta[prim].reset_index(drop=True)
    feats = feats[prim].reset_index(drop=True)
    el_cols = [c for c in feats.columns if c not in ID_COLS]
    F = feats[el_cols].astype(int)
    return meta, F


def build_outcomes(meta, F, min_isolates=MIN_ELEMENT_ISOLATES):
    out, kinds = {}, {}
    for d in DRUGS:
        out[f"R:{d}"] = pd.to_numeric(meta[f"y_{d}"], errors="coerce").to_numpy(dtype=float)
        kinds[f"R:{d}"] = "drug"
    for e in F.columns[F.sum() >= min_isolates]:
        out[e] = F[e].to_numpy(dtype=float)
        kinds[e] = "element"
    return pd.DataFrame(out), kinds


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", default="data/processed/metadata_curated.tsv")
    ap.add_argument("--features", default="data/processed/features_presence.tsv")
    ap.add_argument("--out-dir", default="data/processed")
    ap.add_argument("--report", default="reports/host_analysis_report.md")
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--min-element-isolates", type=int, default=MIN_ELEMENT_ISOLATES)
    ap.add_argument("--min-project", type=int, default=MIN_PROJECT)
    a = ap.parse_args(argv)
    meta, F = load(a)
    outcomes, kinds = build_outcomes(meta, F, a.min_element_isolates)
    flag = (meta["host_group"] == "clinical").to_numpy().astype(int)
    group = pd.factorize(meta["cluster_group"])[0]
    stratum = pd.factorize(meta["serotype"].fillna("unknown"))[0]
    year = pd.to_numeric(meta["collection_year"], errors="coerce").astype(float).to_numpy()
    era = (year >= ERA[0]) & (year <= ERA[1])
    allm = np.ones(len(meta), dtype=bool)
    res = pd.concat([
        run_analysis("crude", outcomes, kinds, flag, np.zeros(len(meta), dtype=int), group, allm, a.n_boot, fisher=True),
        run_analysis("serotype", outcomes, kinds, flag, stratum, group, allm, a.n_boot),
        run_analysis("serotype+era", outcomes, kinds, flag, stratum, group, era, a.n_boot),
    ], ignore_index=True)
    neg = project_contrasts(meta, outcomes, kinds, stratum, a.min_project)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "host_contrasts.tsv", sep="\t", index=False, lineterminator="\n")
    neg.to_csv(out / "host_negative_controls.tsv", sep="\t", index=False, lineterminator="\n")
    write_report(a.report, meta, res, neg)
    print(f"Outcomes: {len(kinds)} ({sum(v == 'element' for v in kinds.values())} elements) x 3 analyses | negative-control studies: {neg['project'].nunique() if len(neg) else 0}")
    print("Report:", a.report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
