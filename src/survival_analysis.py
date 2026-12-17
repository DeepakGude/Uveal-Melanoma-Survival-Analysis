"""Survival scoring and censoring-aware discrimination helpers."""
import numpy as np
from sklearn.model_selection import RepeatedStratifiedKFold

def score_variables(data, variables, time, event):
    from lifelines import CoxPHFitter
    from lifelines.utils import concordance_index
    data = data[[time, event] + variables].dropna().reset_index(drop=True)
    splits = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=0).split(data, data[event])

    scores = []
    for train, test in splits:
        model = CoxPHFitter(penalizer=0.1).fit(data.loc[train], duration_col=time, event_col=event)
        held_out = data.loc[test]
        scores.append(concordance_index(held_out[time], -model.predict_partial_hazard(held_out), held_out[event]))

    return round(np.mean(scores), 2), round(np.std(scores), 2), len(data), int(data[event].sum())

def safe_c(times, risk, events):
    from lifelines.utils import concordance_index
    try:
        return concordance_index(times, -risk, events)
    except ZeroDivisionError:
        return np.nan

def auc_at(horizon, t, e, risk):
    case, ctrl = (t <= horizon) & (e == 1), t > horizon
    if not case.any() or not ctrl.any():
        return np.nan
    a, b = risk[case][:, None], risk[ctrl]
    return float((a > b).mean() + 0.5 * (a == b).mean())
