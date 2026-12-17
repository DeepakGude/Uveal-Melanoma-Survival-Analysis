"""Training-fold feature engineering and survival model fitting."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.decomposition import PCA
from sklearn.model_selection import RepeatedStratifiedKFold
from .survival_analysis import safe_c

# Settings fixed in advance (not tuned on the results)
N_SPLITS, N_REPEATS = 5, 10
N_PCS, N_VARIABLE = 3, 1000
PENALIZER, CHR3_SCALE = 0.1, 100.0

PCS = [f"pc{i + 1}" for i in range(N_PCS)]
MODELS = {
    "Chromosome 3 only": ["chr3"],
    "Genes only (PCA)": PCS,
    "Chromosome 3 + genes (PCA)": ["chr3"] + PCS,
}
BASE_NAME, NEW_NAME = "Chromosome 3 only", "Chromosome 3 + genes (PCA)"

def cross_validate_genes(data, genes, risk_function, shuffle=False, seed=0, repeats=5, n_genes=20):
    from lifelines.utils import concordance_index
    time, event = "pfs_months", "pfs_event"
    outcome = data[[time, event]].reset_index(drop=True)
    expression = genes.loc[data["sample_id"]].reset_index(drop=True)
    if shuffle:
        outcome = outcome.sample(frac=1, random_state=seed).reset_index(drop=True)

    splits = RepeatedStratifiedKFold(n_splits=5, n_repeats=repeats, random_state=seed).split(expression, outcome[event])

    scores = []
    for train, test in splits:
        train_time = outcome[time].iloc[train].values
        train_event = outcome[event].iloc[train].values
        train_genes = expression.iloc[train]

        top = train_genes[train_genes.var().nlargest(1000).index]
        link = top.apply(lambda gene: abs(concordance_index(train_time, -gene, train_event) - 0.5))
        selected = link.nlargest(n_genes).index

        mean, std = train_genes[selected].mean(), train_genes[selected].std()
        train_z = (train_genes[selected] - mean) / std
        test_z = (expression.iloc[test][selected] - mean) / std

        risk = np.asarray(risk_function(train_z, train_time, train_event, test_z))
        scores.append(concordance_index(outcome[time].iloc[test].values, -risk, outcome[event].iloc[test].values))

    return np.mean(scores), np.std(scores)

def cox_risk(train, time, event, test, **penalty):
    from lifelines import CoxPHFitter
    model = CoxPHFitter(**penalty).fit(train.assign(time=time, event=event), "time", "event")
    return model.predict_partial_hazard(test)

def pca_cox(train_z, time, event, test_z):
    pca = PCA(n_components=3, random_state=0).fit(train_z)
    names = ["pattern_1", "pattern_2", "pattern_3"]
    train_patterns = pd.DataFrame(pca.transform(train_z), columns=names)
    test_patterns = pd.DataFrame(pca.transform(test_z), columns=names)
    return cox_risk(train_patterns, time, event, test_patterns, penalizer=0.1)

def forest_risk(train_z, time, event, test_z):
    from sksurv.ensemble import RandomSurvivalForest
    from sksurv.util import Surv
    forest = RandomSurvivalForest(n_estimators=200, min_samples_leaf=5, random_state=0, n_jobs=-1)
    return forest.fit(train_z, Surv.from_arrays(event.astype(bool), time)).predict(test_z)

def get_folds(event, n_repeats, seed=0):
    splitter = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=n_repeats, random_state=seed)
    return [(i // N_SPLITS, tr, te) for i, (tr, te) in enumerate(splitter.split(np.zeros(len(event)), event))]

def fold_features(genes, chr3, tr, te, n_drop=0, drop_genes=None):
    if drop_genes is not None:
        genes = genes.drop(columns=[g for g in drop_genes if g in genes.columns])

    if n_drop > 0 and 0 < chr3[tr].sum() < len(tr):
        ranks = rankdata(genes.iloc[tr].values, axis=0)
        in1 = chr3[tr] == 1
        n1, n0 = in1.sum(), (~in1).sum()
        auc = (ranks[in1].sum(axis=0) - n1 * (n1 + 1) / 2) / (n1 * n0)
        genes = genes.iloc[:, np.sort(np.argsort(-np.abs(auc - 0.5))[n_drop:])]

    top = genes.iloc[tr].var().nlargest(N_VARIABLE).index
    g_tr, g_te = genes.iloc[tr][top], genes.iloc[te][top]
    mean, std = g_tr.mean(), g_tr.std().replace(0, 1)
    z_tr = (g_tr - mean) / std
    pca = PCA(n_components=N_PCS, random_state=0).fit(z_tr)
    p_tr, p_te = pca.transform(z_tr), pca.transform((g_te - mean) / std)
    scale = p_tr.std(axis=0)
    return (pd.DataFrame(p_tr / scale, columns=PCS).assign(chr3=chr3[tr]),
            pd.DataFrame(p_te / scale, columns=PCS).assign(chr3=chr3[te]))

def fit_predict(cols, tr_df, te_df, time_tr, event_tr):
    from lifelines import CoxPHFitter
    d_tr, d_te = tr_df[cols].copy(), te_df[cols].copy()
    if "chr3" in cols:
        d_tr["chr3"] *= CHR3_SCALE
        d_te["chr3"] *= CHR3_SCALE
    d_tr["T"], d_tr["E"] = time_tr, event_tr
    model = CoxPHFitter(penalizer=PENALIZER).fit(d_tr, "T", "E")
    return np.asarray(model.predict_log_partial_hazard(d_te)).ravel()

def run_cv(data, genes, time, event, models=MODELS, n_repeats=N_REPEATS, seed=0,
           n_drop=0, drop_genes=None, gene_order=None):
    t, e = data[time].values.astype(float), data[event].values.astype(int)
    chr3 = data["chr3_loss"].values.astype(float)
    G = genes.loc[data["sample_id"]].reset_index(drop=True)
    if gene_order is not None:
        G = G.iloc[gene_order].reset_index(drop=True)

    fold_scores = {m: [] for m in models}
    store = []
    for rep, tr, te in get_folds(e, n_repeats, seed):
        tr_df, te_df = fold_features(G, chr3, tr, te, n_drop, drop_genes)
        risks = {name: fit_predict(cols, tr_df, te_df, t[tr], e[tr]) for name, cols in models.items()}
        for name, risk in risks.items():
            fold_scores[name].append(safe_c(t[te], risk, e[te]))
        store.append((te, risks))
    return fold_scores, store, t, e
