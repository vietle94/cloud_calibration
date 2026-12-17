import numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent
import pandas as pd
exec(open(HERE / "analyse.py").read().split("ok = P.r.notna()")[0])
mol300 = 1.72e-7 * 8500 * (1 - np.exp(-(P.top_300 + 50) / 8500))
P["x_a300"] = 2 * (P.c * P.B_300 - mol300)
P["y"] = np.log(P.etaS / mo.envelope_mid(P, env))
D = P[P.y.notna() & P.x_a.notna() & P.x_a300.notna() & np.isfinite(P.x_w) & (P.beta_max_below < 3e-6)].copy()

def fe_ols(D, cols, fe="month"):
    # within-month (fixed effects): demean y and x by month
    g = D.groupby(fe)
    y = D.y - g.y.transform("mean")
    X = np.column_stack([D[c] - g[c].transform("mean") for c in cols])
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ b
    s2 = res @ res / (len(y) - X.shape[1] - D[fe].nunique())
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    return " ".join(f"{c}={v:.3g}±{s:.2g}" for c, v, s in zip(cols, b, se))

print("within-month fixed effects, ln(etaS/mid) = month + K x_w + S_a x_a")
for lim in ("x_a", "x_a300"):
    print(f" {lim}: joint: {fe_ols(D, ['x_w', lim])} | alone: {fe_ols(D, [lim])}")
print(f" x_w alone: {fe_ols(D, ['x_w'])}")
print("\nper height band (within month, joint, B up to peak-300 m):")
for hb, d in D.groupby("hb", observed=True):
    if len(d) > 5000:
        print(f" {hb}: n={len(d)} {fe_ols(d, ['x_w', 'x_a300'])}")
print("\nwithin-day fixed effects (removes seasonal and synoptic differences):")
D["day"] = D.datetime.dt.floor("D")
print(" ", fe_ols(D, ["x_w", "x_a300"], "day"))
print("\nday vs night split (within month):")
D["sun"] = D.datetime.dt.hour.between(8, 16)
for k, d in D.groupby("sun"):
    print(f" {'day' if k else 'night'}: {fe_ols(d, ['x_w', 'x_a300'])}")
