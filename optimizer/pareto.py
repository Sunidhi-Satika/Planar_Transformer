"""Pareto front (minimisation) and knee-point ('sweet spot') selection."""
import numpy as np
import pandas as pd


def pareto_mask(costs):
    """Boolean mask of non-dominated rows of an (n, k) array where every column is minimised.
    Sort by the first objective, then keep a point only if no point already on the front is <= in all objectives."""
    c = np.asarray(costs, float)
    order = np.lexsort(c.T[::-1])
    front = []
    keep = np.zeros(len(c), bool)
    for i in order:
        if front:
            F = c[front]
            if np.any(np.all(F <= c[i], axis=1) & np.any(F < c[i], axis=1)):
                continue
        front.append(i)
        keep[i] = True
    return keep


def normalise(df, cols, log_cols=()):
    X = pd.DataFrame(index=df.index)
    for c in cols:
        v = np.log10(df[c]) if c in log_cols else df[c]
        lo, hi = v.min(), v.max()
        X[c] = (v - lo) / (hi - lo) if hi > lo else 0.0
    return X


def knee_scores(front, cols, weights=None, log_cols=()):
    """Distance to the utopia point in normalised objective space (smaller = better balanced 'middle ground').
    Weighted Euclidean norm; weights default to equal."""
    X = normalise(front, cols, log_cols)
    w = np.ones(len(cols)) if weights is None else np.asarray(weights, float)
    return np.sqrt(((X.values * w) ** 2).sum(axis=1) / (w ** 2).sum())


def top_distinct(front, score, n=5, keys=("topo", "sorder", "L", "cu", "f_kHz", "N")):
    """Pick the n best-scoring designs that differ in their structural key (avoids 5 near-duplicates)."""
    f = front.assign(score=score).sort_values("score")
    seen, rows = set(), []
    for _, r in f.iterrows():
        k = tuple(r[c] for c in keys)
        if k in seen:
            continue
        seen.add(k)
        rows.append(r)
        if len(rows) == n:
            break
    return pd.DataFrame(rows)
