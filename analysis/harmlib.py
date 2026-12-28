"""Shared helpers: table loading and small statistical functions.

All inputs are the supporting workbooks (Tables S1-S7) in ../data. Formula cells in those
workbooks are not read; every statistic is recomputed here from the raw columns.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio

DATA = Path(__file__).resolve().parent.parent / "data"
S3 = DATA / "Table_S3_included_trials.xlsx"
S4 = DATA / "Table_S4_blinded_warning_signs.xlsx"
S6 = DATA / "Table_S6_source_data_figures.xlsx"
S7 = DATA / "Table_S7_source_data_Figures_S3-S5.xlsx"


def read_sheet(path: Path, sheet: str | int, header_first_cell: str) -> pd.DataFrame:
    """Read a sheet whose header row is the first row starting with header_first_cell."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.worksheets[sheet] if isinstance(sheet, int) else wb[sheet]
    rows = list(ws.iter_rows(values_only=True))
    hi = next(i for i, r in enumerate(rows) if r and r[0] == header_first_cell)
    header = [str(h).strip() if h is not None else f"_col{j}" for j, h in enumerate(rows[hi])]
    body = [r for r in rows[hi + 1:] if r and r[0] not in (None, "")]
    return pd.DataFrame(body, columns=header)


def col(df: pd.DataFrame, prefix: str) -> str:
    """Return the single column whose name starts with prefix."""
    hits = [c for c in df.columns if c.startswith(prefix)]
    if len(hits) != 1:
        raise KeyError(f"{prefix!r}: {hits}")
    return hits[0]


def num(x) -> float:
    """Convert a cell to float; NaN if empty or not numeric."""
    if x is None:
        return float("nan")
    try:
        return float(str(x).replace(" ", "").replace(" ", "").replace(",", ""))
    except ValueError:
        return float("nan")


def tier(x) -> int:
    """Phase tier (2 or 3) from cells such as '3 (no phase label ...)'."""
    return int(str(x).strip()[0])


def wilson(k: int, n: int, level: float = 0.95) -> tuple[float, float]:
    z = stats.norm.ppf(0.5 + level / 2)
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return centre - half, centre + half


def poisson_exact(k: int, level: float = 0.95) -> tuple[float, float]:
    """Exact (Garwood) confidence interval for a Poisson count."""
    a = 1 - level
    lo = 0.0 if k == 0 else stats.chi2.ppf(a / 2, 2 * k) / 2
    hi = stats.chi2.ppf(1 - a / 2, 2 * (k + 1)) / 2
    return lo, hi


def fisher(a: int, n1: int, b: int, n2: int) -> dict:
    """Fisher's exact test with the conditional maximum-likelihood odds ratio and
    its exact 95% CI (the same estimates as fisher.test in R)."""
    table = [[a, n1 - a], [b, n2 - b]]
    p = stats.fisher_exact(table)[1]
    res = odds_ratio(table, kind="conditional")
    ci = res.confidence_interval(0.95)
    return {"or": res.statistic, "lo": ci.low, "hi": ci.high, "p": p}


def z_from_ci(hr: float, lo: float, hi: float, level: float = 95.0) -> float:
    """z statistic of ln(HR), with the standard error recovered from the reported CI."""
    zc = stats.norm.ppf(0.5 + level / 200)
    se = (math.log(hi) - math.log(lo)) / (2 * zc)
    return math.log(hr) / se


def auc(pos: np.ndarray, neg: np.ndarray) -> float:
    """Area under the ROC curve (Mann-Whitney), ties counted as one half."""
    pos = np.asarray(pos, float)
    neg = np.asarray(neg, float)
    gt = (pos[:, None] > neg[None, :]).sum()
    eq = (pos[:, None] == neg[None, :]).sum()
    return (gt + 0.5 * eq) / (len(pos) * len(neg))


def auc_delong(pos: np.ndarray, neg: np.ndarray) -> tuple[float, float, float]:
    """AUC with a 95% CI from DeLong's variance estimate."""
    pos = np.asarray(pos, float)
    neg = np.asarray(neg, float)
    v10 = np.array([(p > neg).mean() + 0.5 * (p == neg).mean() for p in pos])
    v01 = np.array([(pos > n).mean() + 0.5 * (pos == n).mean() for n in neg])
    a = v10.mean()
    se = math.sqrt(v10.var(ddof=1) / len(pos) + v01.var(ddof=1) / len(neg))
    return a, a - 1.96 * se, a + 1.96 * se


def auc_bootstrap(pos: np.ndarray, neg: np.ndarray, n_boot: int, rng: np.random.Generator) -> np.ndarray:
    """Bootstrap distribution of the AUC, resampling each group with replacement.
    Scores are small non-negative multiples of 0.5, so the AUC is computed from counts."""
    levels = np.unique(np.concatenate([pos, neg]))
    pc = np.array([(pos == v).sum() for v in levels]) / len(pos)
    nc = np.array([(neg == v).sum() for v in levels]) / len(neg)
    P = rng.multinomial(len(pos), pc, size=n_boot) / len(pos)
    N = rng.multinomial(len(neg), nc, size=n_boot) / len(neg)
    below = np.cumsum(N, axis=1) - N          # share of negatives strictly below each level
    return (P * (below + 0.5 * N)).sum(axis=1)


def has(text, pattern: str) -> bool:
    return bool(re.search(pattern, str(text or ""), flags=re.I))
