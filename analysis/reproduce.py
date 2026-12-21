#!/usr/bin/env python3
"""Recompute the statistics reported in 'Adding harm' from the supplementary workbooks.

Usage:
    python analysis/reproduce.py            # print every statistic, write results/
    python analysis/reproduce.py --check    # also compare with analysis/expected.json

Each block names the place in the manuscript or Supplementary Material where the number is used.
Nothing here calls a language model; the AI-assisted steps (search, screening,
extraction, blinded scoring) are documented in the Supplementary Material and their outputs
are the workbooks in data/.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from collections import OrderedDict
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable

from harmlib import (S3, S4, S6, S7, auc_bootstrap, auc_delong, col, fisher, has, num, poisson_exact,
                     read_sheet, tier, wilson, z_from_ci)

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results"
R: "OrderedDict[str, object]" = OrderedDict()


def rnd(x: float, d: int = 2) -> float:
    """Round half up on the decimal representation (1.435 -> 1.44)."""
    q = Decimal(1).scaleb(-d)
    return float(Decimal(repr(float(x))).quantize(q, rounding=ROUND_HALF_UP))


def put(key: str, value, note: str = "") -> None:
    if isinstance(value, (np.integer,)):
        value = int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    R[key] = value
    print(f"{key:58s} {value}{'   # ' + note if note else ''}")


def section(title: str) -> None:
    print(f"\n=== {title} ===")


# --------------------------------------------------------------------------
# Data
# --------------------------------------------------------------------------
T = read_sheet(S6, "Trials", "Trial")            # one row per included trial
T3 = read_sheet(S3, 0, "No.")                    # Table S3
FOREST = read_sheet(S6, "Fig3 Forest", "Section")
FOREST = FOREST[FOREST["HR"].map(num).notna()].reset_index(drop=True)   # drop footnote rows
RATE = read_sheet(S6, "Fig4C Rate", "Period")
K = read_sheet(S4, "Trials", "Card")             # blinded comparison
DELIV = read_sheet(S7, "FigS3_trials", "Trial")
ABS = read_sheet(S7, "FigS4_coding", "ID")
S5F = read_sheet(S7, "FigS5_trials", "Trial")

T["tier"] = T["Phase tier"].map(tier)
T["year"] = T["Year"].map(num)
T["n"] = T["Randomised n"].map(num)
T["n_addon"] = T["n add-on arm"].map(num)
T["n_control"] = T["n control arm"].map(num)
T["hr"] = T["HR"].map(num)
T3["tier"] = T3["Phase tier"].map(tier)
assert len(T) == len(T3) == 120


# --------------------------------------------------------------------------
# 1. The included trials (Results, first two paragraphs; Table 1)
# --------------------------------------------------------------------------
def landscape() -> None:
    section("1. Included trials")
    put("trials.total", len(T))
    put("trials.phase2", int((T.tier == 2).sum()))
    put("trials.phase3", int((T.tier == 3).sum()))
    put("narrow.total", int((T.Strength == "Narrow").sum()))
    put("narrow.phase3", int(((T.Strength == "Narrow") & (T.tier == 3)).sum()))
    put("broad.total", int((T.Strength == "Broad").sum()))
    prim = T["Harm on primary endpoint"]
    put("narrow.harm_on_primary", int(((T.Strength == "Narrow") & (prim == "Yes")).sum()))
    put("primary.harm_yes", int((prim == "Yes").sum()))
    put("primary.harm_no_or_unclear", int((prim != "Yes").sum()))
    basis = T[col(T, "Inclusion basis")]
    put("basis.A", int((basis == "A").sum()))
    put("basis.B_only", int((basis == "B").sum()))
    put("basis.A_and_B", int((basis == "A+B").sum()))

    # Reasons for the broad label, from the free-text column of Supplementary Table S3.
    # A trial can have more than one reason. Fragments are split on semicolons
    # outside parentheses.
    reason = col(T3, "Reason for broad")
    broad = T3[T3["Evidence strength"] == "Broad"]
    pats = {
        "nonprimary": r"other than the primary|a secondary endpoint|not on the primary endpoint"
                      r"|harm on overall survival only",
        "deaths_only": r"early stopping or unblinding for excess deaths",
        "interim": r"interim|not confirmed in the mature report",
        "ci_80_90": r"\b(80|90)% confidence interval",
    }
    not_a_reason = r"is not itself a reason"

    def fragments(s: str) -> list[str]:
        return [f.strip() for f in re.split(r";(?![^()]*\))", str(s)) if f.strip()]

    def other(s: str) -> bool:
        return any(not any(re.search(p, f, re.I) for p in pats.values())
                   and not re.search(not_a_reason, f, re.I) for f in fragments(s))

    # counts for table 1: all trials, then phase 3 tier
    put("table1.narrow", [int((T3["Evidence strength"] == "Narrow").sum()),
                          int(((T3["Evidence strength"] == "Narrow") & (T3.tier == 3)).sum())])
    put("table1.broad", [len(broad), int((broad.tier == 3).sum())])
    for k, p in pats.items():
        m = broad[reason].map(lambda s: has(s, p.replace("|not confirmed in the mature report", "")))
        put(f"broad.{k}", int(m.sum()))
        put(f"table1.{k}", [int(m.sum()), int((m & (broad.tier == 3)).sum())])
    m = broad[reason].map(other)
    put("broad.other_uncertain", int(m.sum()))
    put("table1.other_uncertain", [int(m.sum()), int((m & (broad.tier == 3)).sum())])
    put("trials.without_80_90_ci", len(T) - R["broad.ci_80_90"])
    mixed = col(T3, "Benefit on another")
    put("mixed.benefit_other_endpoint", int(T3[mixed].notna().sum()))
    put("table1.mixed", [int(T3[mixed].notna().sum()), int((T3[mixed].notna() & (T3.tier == 3)).sum())])
    put("mixed.all_broad", bool((T3.loc[T3[mixed].notna(), "Evidence strength"] == "Broad").all()))
    put("registry_only", int(T[col(T, "Result only in registry")].notna().sum()))

    put("patients.randomised", int(T.n.sum()), f"{int(T.n.isna().sum())} trial without a sample size")
    arms = T.n_addon.notna() & T.n_control.notna()
    put("patients.trials_with_arm_sizes", int(arms.sum()))
    put("patients.compared_arms", int((T.n_addon + T.n_control)[arms].sum()))
    put("patients.addon_arms", int(T.n_addon.sum()))
    put("patients.addon_since_2010", int(T.n_addon[T.year >= 2010].sum()))
    put("patients.addon_since_2010_pct", rnd(100 * T.n_addon[T.year >= 2010].sum() / T.n_addon.sum(), 1))
    put("size.median_phase2", T.n[T.tier == 2].median())
    put("size.median_phase3", T.n[T.tier == 3].median())
    put("size.phase3_under_200", int(((T.tier == 3) & (T.n < 200)).sum()))

    cls = T["Drug class of add-on"]
    singles = int((cls == "Other (one each)").sum())
    put("classes.total", int(cls[cls != "Other (one each)"].nunique()) + singles)
    put("classes.single_trial", singles)
    for name in ["Cytotoxic intensification", "Anti-angiogenic", "Supportive or repurposed",
                 "Anti-EGFR antibody", "Cytokine or immunostimulant", "PI3K/AKT/mTOR or SRC inhibitor",
                 "Immune checkpoint or co-stimulatory antibody", "Apoptosis (BCL-2, IAP)", "IGF-1R inhibitor"]:
        put(f"class.{name}", int((cls == name).sum()))
    chemo = T.Backbone.isin(["Chemotherapy", "Chemoradiation"]).sum()
    lo, hi = wilson(int(chemo), len(T))
    put("backbone.chemo_containing", int(chemo))
    put("backbone.chemo_pct_ci", [rnd(100 * chemo / len(T), 0), rnd(100 * lo, 0), rnd(100 * hi, 0)])

    pat = T["Pattern of harm"]
    for name in ["Toxicity compromises the backbone", "Pharmacological or biological antagonism",
                 "Add-on with little standalone activity", "Wrong population or setting",
                 "Supportive or repurposed adjunct", "Immune interaction", "Unexplained"]:
        put(f"pattern.{name}", [int((pat == name).sum()), int(((pat == name) & (T.tier == 3)).sum())],
            "all, phase 3 tier")

    unexplained = T3["Pattern of harm"] == "Unexplained"
    put("unexplained.broad", int((unexplained & (T3["Evidence strength"] == "Broad")).sum()))
    put("unexplained.phase2", int((unexplained & (T3.tier == 2)).sum()))

    weak = T3.loc[T3.tier == 3, col(T3, "Weakest evidence")].map(lambda s: str(s).split(";")[0].strip())
    put("pretrial.phase3_assessed", int(len(weak)))
    put("pretrial.none_found", int((weak == "None found").sum()))
    put("pretrial.with_weakness", int((weak != "None found").sum()))
    put("pretrial.with_weakness_pct", rnd(100 * (weak != "None found").mean(), 0))


# --------------------------------------------------------------------------
# 2. Hazard ratios (Figure 3) and timeline (Figure 4A-B)
# --------------------------------------------------------------------------
def hazard_ratios() -> None:
    section("2. Hazard ratios and timeline")
    h = T[T.hr.notna()]
    put("hr.trials", len(h))
    put("hr.overall_survival", int((h["Plotted endpoint"] == "OS").sum()))
    put("hr.not_plotted", len(T) - len(h))
    put("hr.median_phase3", rnd(h.hr[h.tier == 3].median()))
    put("hr.median_phase2", rnd(h.hr[h.tier == 2].median()))
    put("hr.range", [float(h.hr.min()), float(h.hr.max())])
    nar = h[h.Strength == "Narrow"]
    put("hr.narrow_trials", [len(nar), int((nar["Plotted endpoint"] == "OS").sum())], "all, overall survival")
    put("hr.narrow_median_phase3", [rnd(nar.hr[nar.tier == 3].median()), int((nar.tier == 3).sum())])
    put("hr.narrow_median_phase2", [rnd(nar.hr[nar.tier == 2].median()), int((nar.tier == 2).sum())])

    # Later, more mature estimates replace the qualifying ones (Supplementary Methods S3.3)
    f = FOREST.copy()
    f["hr"] = f["HR"].map(num)
    f["later"] = f[col(f, "Later HR")].map(num)
    f["p3"] = f["Section"].astype(str).str.startswith("Phase 3")
    f["sub"] = f["later"].where(f["later"].notna(), f["hr"])
    put("later.estimates", int(f.later.notna().sum()))
    put("later.median_phase3_after", [rnd(f.hr[f.p3].median()), rnd(f["sub"][f.p3].median()), int(f.p3.sum())])
    put("later.median_phase2_after", [rnd(f.hr[~f.p3].median()), rnd(f["sub"][~f.p3].median()), int((~f.p3).sum())])

    y = T.year
    put("years.before_1995", int((y < 1995).sum()))
    put("years.1995_2004", int(((y >= 1995) & (y <= 2004)).sum()))
    put("years.2005_2014", int(((y >= 2005) & (y <= 2014)).sum()))
    put("years.since_2015", int((y >= 2015).sum()))
    put("hr_reported.before_2005", [int((T.hr.notna() & (y < 2005)).sum()), int((y < 2005).sum())])
    put("hr_reported.from_2005", [int((T.hr.notna() & (y >= 2005)).sum()), int((y >= 2005).sum())])


# --------------------------------------------------------------------------
# 3. Harmful trials per 1000 frame records (Figure 4C; Supplementary Methods S3.2)
# --------------------------------------------------------------------------
def poisson_rr(counts: np.ndarray, exposure: np.ndarray) -> tuple[float, float, float, float]:
    """Poisson regression of count on period (0-3) with log(exposure) as offset.
    Returns the rate ratio per period, its 95% CI and the Wald p value."""
    x = sm.add_constant(np.arange(len(counts), dtype=float))
    fit = sm.GLM(counts, x, family=sm.families.Poisson(), offset=np.log(exposure)).fit()
    b, se = fit.params[1], fit.bse[1]
    return math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se), float(fit.pvalues[1])


def rates() -> None:
    section("3. Rate per 1000 frame records")
    frame = RATE["Frame records"].map(num).to_numpy()[:4]
    allh = RATE[col(RATE, "Harmful phase 3-tier trials")].map(num).to_numpy()[:4]
    nar = RATE["Narrow trials in frame"].map(num).to_numpy()[:4]
    put("frame.records", int(frame.sum()))
    put("frame.harmful_phase3", int(allh.sum()))
    put("frame.narrow_phase3", int(nar.sum()))
    for i, per in enumerate(RATE["Period"][:4]):
        lo, hi = poisson_exact(int(allh[i]))
        put(f"rate.{per}", [rnd(1000 * allh[i] / frame[i], 1), rnd(1000 * lo / frame[i], 1), rnd(1000 * hi / frame[i], 1)])
    rr = poisson_rr(allh, frame)
    put("rate.trend_all", [rnd(rr[0]), rnd(rr[1]), rnd(rr[2]), rnd(rr[3])], "rate ratio per period, CI, p")
    rr = poisson_rr(nar, frame)
    put("rate.trend_narrow", [rnd(rr[0]), rnd(rr[1]), rnd(rr[2]), rnd(rr[3])])


# --------------------------------------------------------------------------
# 4. Blinded comparison (Figure 5A-B; Supplementary Methods S2)
# --------------------------------------------------------------------------
SIGNS = list(K.columns[10:17])


def blinded() -> None:
    section("4. Blinded comparison")
    k = K[K.Group.isin(["Harmful", "Neutral", "Successful"])].copy()
    yes = (k[SIGNS] == "yes")
    poss = k[SIGNS].isin(["yes", "possible"])
    k["n_yes"] = yes.sum(axis=1)
    k["any"] = yes.any(axis=1)
    k["half"] = yes.sum(axis=1) + 0.5 * (k[SIGNS] == "possible").sum(axis=1)
    grp = {g: k[k.Group == g] for g in ["Harmful", "Neutral", "Successful"]}
    for g, d in grp.items():
        put(f"blind.{g}.n", len(d))
        put(f"blind.{g}.any_sign", [int(d["any"].sum()), rnd(100 * d["any"].mean(), 0)])
        put(f"blind.{g}.two_or_more", [int((d.n_yes >= 2).sum()), rnd(100 * (d.n_yes >= 2).mean(), 0)])
        put(f"blind.{g}.mean_signs", rnd(d.n_yes.mean()))
        put(f"blind.{g}.recognised", int((d["Assessor recognised trial"].astype(str).str.lower() == "yes").sum()))

    # Mantel-Haenszel odds ratio for at least one sign, harmful versus successful,
    # stratified by publication period and backbone
    hs = k[k.Group.isin(["Harmful", "Successful"])]
    tables = []
    for _, d in hs.groupby(["Period", "Backbone"]):
        a = int(((d.Group == "Harmful") & d["any"]).sum())
        b = int(((d.Group == "Harmful") & ~d["any"]).sum())
        c = int(((d.Group == "Successful") & d["any"]).sum())
        e = int(((d.Group == "Successful") & ~d["any"]).sum())
        if (a + b) and (c + e):
            tables.append(np.array([[a, b], [c, e]]))
    st = StratifiedTable(tables)
    lo, hi = st.oddsratio_pooled_confint()
    put("blind.mh_or_any_sign", [rnd(st.oddsratio_pooled, 1), rnd(lo, 1), rnd(hi, 1)])

    # Discrimination: AUC of the number of signs, harmful versus successful.
    # CI by DeLong's method; a bootstrap (100 000 resamples) is run as a check.
    for key, column in (("blind.auc", "n_yes"), ("blind.auc_half", "half")):
        pos = grp["Harmful"][column].to_numpy()
        neg = grp["Successful"][column].to_numpy()
        a, lo, hi = auc_delong(pos, neg)
        put(key, [rnd(a), rnd(lo), rnd(hi)])
        rng = np.random.default_rng(20261111)
        boot = auc_bootstrap(pos, neg, 100_000, rng)
        put(key + "_bootstrap_ci", [rnd(np.percentile(boot, 2.5)), rnd(np.percentile(boot, 97.5))])

    # Each sign under both scoring rules, harmful versus successful and versus neutral
    rows = []
    for s in SIGNS:
        for rule, m in (("yes", yes), ("yes or possible", poss)):
            h = int(m.loc[grp["Harmful"].index, s].sum())
            for other in ("Successful", "Neutral"):
                o = int(m.loc[grp[other].index, s].sum())
                f = fisher(h, 54, o, 118)
                rows.append({"sign": s, "rule": rule, "comparison": f"harmful vs {other.lower()}",
                             "harmful": h, "other": o, **f})
    tests = pd.DataFrame(rows)
    tests["p_bonferroni"] = (tests.p * len(tests)).clip(upper=1)
    tests.to_csv(OUT / "blinded_per_sign_tests.csv", index=False)
    put("blind.tests_run", len(tests))
    w = tests[(tests.sign == "Weak standalone activity") & (tests.rule == "yes or possible")
              & (tests.comparison == "harmful vs successful")].iloc[0]
    put("blind.weak_standalone.counts", [int(w.harmful), 54, int(w.other), 118])
    put("blind.weak_standalone.or_ci", [rnd(w["or"], 1), rnd(w.lo, 1), rnd(w.hi, 1)])
    put("blind.weak_standalone.p", float(f"{w.p:.2g}"))
    put("blind.weak_standalone.p_bonferroni", float(f"{w.p_bonferroni:.1g}"))
    put("blind.significant_after_bonferroni", int((tests.p_bonferroni < 0.05).sum()))
    put("blind.significant_unadjusted", int((tests.p < 0.05).sum()))
    wn = tests[(tests.sign == "Weak standalone activity") & (tests.rule == "yes or possible")
               & (tests.comparison == "harmful vs neutral")].iloc[0]
    put("blind.weak_standalone.neutral", [int(wn.other), 118, float(f"{wn.p:.2g}")])

    # Narrow phase 3-tier trials among the scored harmful trials
    narrow_names = set(T.Trial[(T.Strength == "Narrow") & (T.tier == 3)])
    nar = grp["Harmful"][grp["Harmful"].Trial.isin(narrow_names)]
    put("blind.narrow_scored", len(nar))
    if len(nar):
        a = int(poss.loc[nar.index, "Weak standalone activity"].sum())
        f = fisher(a, len(nar), int(w.other), 118)
        put("blind.narrow.weak_standalone", [a, len(nar)])
        put("blind.narrow.or_ci", [rnd(f["or"], 1), rnd(f["lo"], 1), rnd(f["hi"], 1)])
        put("blind.narrow.p", float(f"{f['p']:.1g}"))
        put("blind.narrow.p_bonferroni", float(f"{min(1, f['p'] * len(tests)):.1g}"))


# --------------------------------------------------------------------------
# 5. Backbone delivery, abstracts and how harm became apparent (Supplementary Figures S3-S5)
# --------------------------------------------------------------------------
def reporting() -> None:
    section("5. Backbone delivery, abstracts, detection")
    by_arm = DELIV["Backbone delivery reported by arm"]
    for v in ["yes", "includes add-on only", "pooled only", "no"]:
        put(f"delivery.{v}", int((by_arm == v).sum()))
    d = DELIV.copy()
    d["amount"] = d["Amount, median %"].map(num)
    d["loss"] = d["Loss, median pp"].map(num)
    tox = d["Pattern of harm"] == "Toxicity compromises the backbone"
    for lab, m in (("toxicity", tox), ("other", ~tox)):
        a = d[m & d.amount.notna()]
        put(f"delivery.amount_lower.{lab}", [int((a.amount < 95).sum()), len(a)])
        l = d[m & d.loss.notna()]
        put(f"delivery.loss_more.{lab}", [int((l.loss > 0).sum()), len(l)])

    put("abstracts.total", len(ABS))
    put("abstracts.no_harm_conclusion", int((ABS["Final: conclusion"] != "harm").sum()))
    put("abstracts.favourable_statement", int((ABS["Final: spin"] == "yes").sum()))
    put("abstracts.no_conclusion", int((ABS["Final: conclusion"] == "none").sum()))

    how = S5F["How the harm became apparent"]
    put("detect.final_analysis", int((how == "Final analysis").sum()))
    put("detect.stopped_for_deaths", int(how.str.startswith("Stopped early").sum()))
    put("detect.interim", int(how.str.startswith("Interim").sum()))
    put("detect.before_final", int((how != "Final analysis").sum()))


# --------------------------------------------------------------------------
# 6. Trials missed by both searches (Supplementary Methods S3.5)
# --------------------------------------------------------------------------
def chapman(n1: int, n2: int, m: int) -> tuple[float, float, float]:
    est = (n1 + 1) * (n2 + 1) / (m + 1) - 1
    var = (n1 + 1) * (n2 + 1) * (n1 - m) * (n2 - m) / ((m + 1) ** 2 * (m + 2))
    return est, est - 1.96 * math.sqrt(var), est + 1.96 * math.sqrt(var)


def capture_recapture() -> None:
    section("6. Capture-recapture")
    main, supp, both = 82, 76, 56      # counts stated in Supplementary Methods S3.5
    est, lo, hi = chapman(main, supp, both)
    put("chapman.inputs", [main, supp, both])
    put("chapman.estimate_ci", [rnd(est, 1), rnd(lo, 1), rnd(hi, 1)])
    found = main + supp - both
    put("chapman.missed_ci", [round(est - found), round(lo - found), round(hi - found)])


# --------------------------------------------------------------------------
# 7. Chance findings (Supplementary Methods S3.7)
# --------------------------------------------------------------------------
def chance() -> None:
    section("7. Chance findings")
    # (a) Share of phase 3 add-on trial reports that were harmful.
    # Pilot sample of the frame without the harmful trials (Supplementary Methods S2,
    # deviation 1; S3.1): 40 records per publication period in fixed random order,
    # of which 11, 3, 6 and 5 reported an eligible phase 3 add-on trial (secondary
    # reports excluded). The sample is stratified by period, so the number of such
    # reports in the frame is estimated period by period and summed.
    pilot_n = np.array([40, 40, 40, 40])
    pilot_k = np.array([11, 3, 6, 5])
    frame = RATE["Frame records"].map(num).to_numpy()[:4]
    harm_p = RATE[col(RATE, "Harmful phase 3-tier trials")].map(num).to_numpy()[:4]
    harmful, narrow = R["frame.harmful_phase3"], R["frame.narrow_phase3"]
    non_harmful = frame - harm_p
    share = pilot_k / pilot_n
    est = float((non_harmful * share).sum())
    se = math.sqrt(float((non_harmful ** 2 * share * (1 - share) / pilot_n).sum()))
    lo, hi = est - 1.96 * se, est + 1.96 * se
    put("chance.pilot", [int(pilot_k.sum()), int(pilot_n.sum())])
    put("chance.addon_reports_non_harmful", [int(round(est, -1)), int(round(lo, -1)), int(round(hi, -1))])
    tot = [est + harmful, lo + harmful, hi + harmful]
    put("chance.addon_reports", [int(round(x, -1)) for x in tot], "including the harmful trials; estimate, 95% CI")
    put("chance.harmful_share_pct", [rnd(100 * harmful / tot[0], 1), rnd(100 * harmful / tot[2], 1), rnd(100 * harmful / tot[1], 1)])
    put("chance.narrow_share_pct", [rnd(100 * narrow / (est + narrow), 1), rnd(100 * narrow / (hi + narrow), 1), rnd(100 * narrow / (lo + narrow), 1)])
    # (b) Expected number with a significantly worse primary endpoint if no add-on had any effect:
    # a two-sided test at 0.05 errs in the direction of harm in 2.5% of trials.
    put("chance.expected_if_all_inert", [int(round(0.025 * x)) for x in tot])
    put("chance.expected_if_two_thirds_inert", [int(round(0.025 * x * 2 / 3)) for x in tot])

    # (c) Distribution of the qualifying results (p-curve).
    PATTERN = dict(zip(T["Trial"].astype(str).str.strip(), T["Pattern of harm"]))
    f = FOREST.copy()
    rows = []
    for _, r in f.iterrows():
        hr, lo_, hi_ = num(r["HR"]), num(r["CI low"]), num(r["CI high"])
        if any(math.isnan(v) for v in (hr, lo_, hi_)):
            continue
        level = num(r["CI level (%)"])
        z = z_from_ci(hr, lo_, hi_, 95.0 if math.isnan(level) else level)
        rows.append({"trial": r["Trial"], "phase3": str(r["Section"]).startswith("Phase 3"),
                     "narrow": str(r[col(f, "Narrow")]).lower() == "yes", "endpoint": r["Endpoint"],
                     "pattern": PATTERN[str(r["Trial"]).strip()],
                     "hr": hr, "ci_low": lo_, "ci_high": hi_, "ci_level": level, "z": z,
                     "p_two_sided": 2 * (1 - stats.norm.cdf(z))})
    z = pd.DataFrame(rows)
    z.to_csv(OUT / "chance_z_values.csv", index=False)
    put("pcurve.hr_with_ci", len(z))
    sig = z[z.z >= stats.norm.ppf(0.975)]
    put("pcurve.significant_95", len(sig))
    put("pcurve.below_threshold", len(z) - len(sig), "80% or 90% CIs, or rounding at the limit")

    def curve(label: str, d: pd.DataFrame) -> None:
        n_ = len(d)
        # pp value: probability of a result at least this extreme given p<0.05 in
        # the direction of harm and no true effect; uniform under that hypothesis
        pp = (1 - stats.norm.cdf(d.z)) / 0.025
        stouffer = stats.norm.ppf(np.clip(np.asarray(pp, float), 1e-12, 1)).sum() / math.sqrt(n_)
        p_skew = stats.norm.cdf(stouffer)
        p01 = int((d.p_two_sided < 0.01).sum())
        p025 = int((d.p_two_sided < 0.025).sum())
        p_binom = stats.binomtest(p025, n_, 0.5, alternative="greater").pvalue
        put(f"pcurve.{label}", {"n": n_, "p<0.01": p01, "pct<0.01": rnd(100 * p01 / n_, 0),
                                "p<0.025": p025, "pct<0.025": rnd(100 * p025 / n_, 0),
                                "stouffer_p": float(f"{p_skew:.2g}"), "binomial_p": float(f"{p_binom:.2g}")})

    curve("all", sig)
    curve("narrow", sig[sig.narrow])
    curve("broad", sig[~sig.narrow])
    curve("phase3", sig[sig.phase3])
    curve("phase2", sig[~sig.phase3])
    curve("overall_survival", sig[sig.endpoint == "OS"])
    # Post hoc split (1 December 2026): trials without an apparent explanation for
    # the harm against trials with an identified pattern.
    curve("unexplained", sig[sig.pattern == "Unexplained"])
    curve("explained", sig[sig.pattern != "Unexplained"])


# --------------------------------------------------------------------------
# 8. Reason for early stopping (Supplementary Table S3; Discussion; Supplementary Methods S1.8)
# --------------------------------------------------------------------------
def stopping() -> None:
    section("8. Reason for early stopping")
    reason = T3[col(T3, "Reason for early stopping")].astype(str).str.strip()
    worse = reason.str.contains("worse outcome with the add-on", case=False)
    futility = reason.str.contains("futility", case=False)
    none = reason == "None reported"
    after_primary = reason.str.startswith("None; study ended after the primary analysis")
    other_only = reason.str.startswith("Other") & ~worse
    early = ~none & ~after_primary
    assert int(none.sum() + after_primary.sum() + worse.sum() + (futility & ~worse).sum() + other_only.sum()) == len(T3)
    p3 = T3.tier == 3

    def both(mask) -> list[int]:
        return [int(mask.sum()), int((mask & p3).sum())]

    put("stop.none_reported", both(none), "all, phase 3 tier")
    put("stop.ended_after_primary_analysis", both(after_primary))
    put("stop.early_any_reason", both(early))
    put("stop.worse_outcome", both(worse))
    put("stop.worse_outcome_and_futility", both(worse & futility))
    put("stop.futility_alone", both(futility & ~worse))
    put("stop.other_alone", both(other_only))
    # every trial that Supplementary Figure S5 shows as stopped for excess deaths gives a worse outcome as the reason
    how = dict(zip(S5F["Trial"].astype(str).str.strip(), S5F["How the harm became apparent"]))
    deaths = T3["Trial"].astype(str).str.strip().map(how).str.startswith("Stopped early")
    put("stop.figS5_deaths_with_worse_outcome", [int((deaths & worse).sum()), int(deaths.sum())])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="compare with analysis/expected.json")
    args = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    landscape(); hazard_ratios(); rates(); blinded(); reporting(); capture_recapture(); chance(); stopping()
    (OUT / "numbers.json").write_text(json.dumps(R, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    if not args.check:
        return 0
    expected = json.loads((Path(__file__).parent / "expected.json").read_text(encoding="utf-8"))
    bad = [(k, v, R.get(k)) for k, v in expected.items() if R.get(k) != v]
    print(f"\nChecked {len(expected)} values against the manuscript: {len(expected) - len(bad)} match")
    for k, v, got in bad:
        print(f"  MISMATCH {k}: manuscript {v}, recomputed {got}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
