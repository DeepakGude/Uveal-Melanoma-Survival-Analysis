"""Matched model comparison, bootstrap and conditional permutation."""
import numpy as np
import pandas as pd
from .survival_analysis import safe_c, auc_at
from .modeling import MODELS, BASE_NAME, NEW_NAME, run_cv

def _nanmean(values):
    return np.nanmean(values) if np.isfinite(values).any() else np.nan

def _fold_metrics(store, t, e, weights, horizon):
    c = {m: [] for m in MODELS}
    a = {m: [] for m in MODELS}
    for te, risks in store:
        pos = np.repeat(np.arange(len(te)), weights[te])
        if len(pos) == 0 or e[te][pos].sum() == 0:
            continue
        tt, ee = t[te][pos], e[te][pos]
        for m in MODELS:
            c[m].append(safe_c(tt, risks[m][pos], ee))
            a[m].append(auc_at(horizon, tt, ee, risks[m][pos]))
    return {m: _nanmean(c[m]) for m in c}, {m: _nanmean(a[m]) for m in a}

def summarize(fold_scores, store, t, e, n_boot=500, horizon=36, seed=1):
    _, auc = _fold_metrics(store, t, e, np.ones(len(t), int), horizon)
    table = pd.DataFrame({
        "Score (C-index)": {m: np.nanmean(s) for m, s in fold_scores.items()},
        "Spread": {m: np.nanstd(s) for m, s in fold_scores.items()},
        f"AUC at {horizon} months": {m: auc[m] for m in fold_scores},
    })
    paired = np.array(fold_scores[NEW_NAME]) - np.array(fold_scores[BASE_NAME])
    paired = paired[np.isfinite(paired)]

    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        weights = np.bincount(rng.integers(0, len(t), len(t)), minlength=len(t))
        c = _fold_metrics(store, t, e, weights, horizon)[0]
        diff = c[NEW_NAME] - c[BASE_NAME]
        if np.isfinite(diff):
            boots.append(diff)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return table.round(2), {"added_score": paired.mean(), "ci_low": lo, "ci_high": hi}

def permutation_test(data, genes, time, event, n_perm=100, n_repeats=3, seed=0, **kw):
    two = {k: MODELS[k] for k in (BASE_NAME, NEW_NAME)}
    chr3 = data["chr3_loss"].values

    def added(order):
        fs, *_ = run_cv(data, genes, time, event, two, n_repeats, seed, gene_order=order, **kw)
        return np.nanmean(fs[NEW_NAME]) - np.nanmean(fs[BASE_NAME])

    observed = added(None)
    rng = np.random.default_rng(seed + 100)
    null = []
    for _ in range(n_perm):
        order = np.arange(len(data))
        for grp in (0, 1):
            idx = np.where(chr3 == grp)[0]
            order[idx] = rng.permutation(idx)
        null.append(added(order))
    p = (1 + np.sum(np.array(null) >= observed)) / (1 + n_perm)
    return observed, np.array(null), p

def analyse(patients, genes, time="pfs_months", event="pfs_event", n_perm=100, **kw):
    d = patients.dropna(subset=[time, event, "chr3_loss"]).reset_index(drop=True)
    fold_scores, store, t, e = run_cv(d, genes, time, event, **kw)
    table, added = summarize(fold_scores, store, t, e)
    p = permutation_test(d, genes, time, event, n_perm=n_perm, **kw)[2] if n_perm else np.nan
    return table, {"patients": len(d), "events": int(e.sum()), **added, "perm_p": p}
