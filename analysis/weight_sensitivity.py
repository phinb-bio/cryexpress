#!/usr/bin/env python3
"""Weight sensitivity analysis for the CryExpress locus score.

Reproduces the shipped weighting, then asks whether the reported AUC depends on
that particular choice of weights. Input is Table S2 of the supplementary data.

Usage:  python weight_sensitivity.py S2_locus_scores.csv out_prefix
"""
import sys
import numpy as np
import pandas as pd

SEED = 20261114
COMPONENTS = {
    "orf": "c1_orf_integrity",
    "promoter": "c2_promoter",
    "regulator": "c3_host_regulators",
    "sd": "c4_rbs_stab_sd",
    "terminator": "c5_terminator",
    "helper": "c6_helper_protein",
}
SHIPPED = {"orf": 0.30, "promoter": 0.25, "regulator": 0.15,
           "sd": 0.10, "terminator": 0.10, "helper": 0.10}
KEYS = list(COMPONENTS)


def load(path):
    df = pd.read_csv(path)
    for col in list(COMPONENTS.values()) + ["weighted_score", "ms_label"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    lab = df.dropna(subset=["ms_label"]).reset_index(drop=True)
    used = [[u.strip() for u in str(r).split("|") if u.strip()]
            for r in lab["components_used_in_score"]]
    mat = np.array([[lab.loc[i, COMPONENTS[k]] if k in used[i] else np.nan
                     for k in KEYS] for i in range(len(lab))])
    return lab, mat, lab["ms_label"].to_numpy(int), lab["strain"].to_numpy()


def score(mat, weights):
    """Weighted mean over the components applicable at each locus.

    A locus whose applicable components all carry zero weight has no score
    under that weighting and is returned as NaN, not as zero.
    """
    w = np.array([weights[k] for k in KEYS])
    mask = ~np.isnan(mat)
    num = np.nansum(np.where(mask, mat * w, 0.0), axis=1)
    den = (mask * w).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = 100.0 * num / den
    return np.where(den > 0, out, np.nan)


def auc(scores, labels):
    """AUC over the loci that have a score; NaN scores are dropped."""
    keep = ~np.isnan(scores)
    scores, labels = scores[keep], labels[keep]
    pos, neg = scores[labels == 1], scores[labels == 0]
    if pos.size == 0 or neg.size == 0:
        return np.nan
    gt = pos[:, None] > neg[None, :]
    eq = pos[:, None] == neg[None, :]
    return float((gt + 0.5 * eq).mean())


def n_scored(scores):
    return int((~np.isnan(scores)).sum())


def main(path, prefix):
    lab, mat, y, strain = load(path)
    rng = np.random.default_rng(SEED)
    rows = []

    s = score(mat, SHIPPED)
    assert np.nanmax(np.abs(s - lab["weighted_score"].to_numpy())) < 0.01
    rows.append(("shipped weights", auc(s, y),
                 *[auc(s[strain == t], y[strain == t]) for t in sorted(set(strain))]))

    equal = {k: 1 / 6 for k in KEYS}
    s_eq = score(mat, equal)
    rows.append(("equal weights", auc(s_eq, y),
                 *[auc(s_eq[strain == t], y[strain == t]) for t in sorted(set(strain))]))

    for drop in KEYS:
        w = {k: (0.0 if k == drop else SHIPPED[k]) for k in KEYS}
        if sum(w.values()) == 0:
            continue
        s_d = score(mat, w)
        rows.append((f"without {drop}", auc(s_d, y),
                     *[auc(s_d[strain == t], y[strain == t]) for t in sorted(set(strain))]))

    for only in KEYS:
        w = {k: (1.0 if k == only else 0.0) for k in KEYS}
        s_o = score(mat, w)
        rows.append((f"{only} alone (n={n_scored(s_o)})", auc(s_o, y),
                     *[auc(s_o[strain == t], y[strain == t]) for t in sorted(set(strain))]))

    cols = ["weighting", "pooled"] + sorted(set(strain))
    table = pd.DataFrame(rows, columns=cols).round(4)
    table.to_csv(f"{prefix}_weightings.csv", index=False)

    draws = rng.dirichlet(np.ones(len(KEYS)), size=5000)
    aucs = np.array([auc(score(mat, dict(zip(KEYS, d))), y) for d in draws])
    q = np.percentile(aucs, [0, 2.5, 25, 50, 75, 97.5, 100])
    dist = pd.DataFrame({
        "statistic": ["n_draws", "min", "p2.5", "p25", "median", "p75", "p97.5",
                      "max", "mean", "fraction >= 0.80", "fraction >= shipped"],
        "value": [len(aucs), *np.round(q[:1], 4), *np.round(q[1:], 4),
                  round(aucs.mean(), 4), round((aucs >= 0.80).mean(), 4),
                  round((aucs >= auc(s, y)).mean(), 4)][:11],
    })
    dist.to_csv(f"{prefix}_dirichlet.csv", index=False)
    print(table.to_string(index=False))
    print()
    print(dist.to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "sensitivity")
