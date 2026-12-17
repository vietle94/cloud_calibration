import numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent
import pandas as pd
exec(open(HERE / "analyse2.py").read().split('print("within-month fixed effects')[0])
grid = mo.c_grid(run_config("result_v1", vconfig()))
edges = [500, 800, 1100, 1500, 2000, 2500, 3200, 4000]
D["b"] = pd.cut(D.height, edges)
rows = []
for (m, b), g in D.groupby(["month", "b"], observed=True):
    if len(g) > 500:
        rows.append(dict(month=m, band=str(b), n=len(g), c=mo.fit(g, env, grid)[0],
                         x_w=g.x_w.median(), iwv=g.iwv.median(), x_a=g.x_a300.median(), T2h=g.T2_cl61.median()))
B = pd.DataFrame(rows)
B["y"] = np.log(B.c)
print(len(B), "month x band cells,", B.month.nunique(), "months")

def fe(B, cols):
    g = B.groupby("month")
    y = B.y - g.y.transform("mean")
    X = np.column_stack([B[c] - g[c].transform("mean") for c in cols])
    w = B.n.to_numpy()
    W = np.sqrt(w)
    b, *_ = np.linalg.lstsq(X * W[:, None], y * W, rcond=None)
    res = (y - X @ b)
    alpha = (B.y - X @ b - 0).groupby(B.month).apply(lambda s: s.mean()) if False else None
    return b

for cols in (["x_w"], ["x_w", "x_a"]):
    b = fe(B, cols)
    print("across bands within months:", dict(zip(cols, np.round(b, 3))))
    # month terms after removing these effects
    adj = B.y - sum(bi * B[c] for bi, c in zip(b, cols))
    alpha = adj.groupby(B.month).apply(lambda s: np.average(s, weights=B.n[s.index]))
    iwvm = D.groupby("month").iwv.median()
    seas = pd.DataFrame({"alpha": np.exp(alpha), "iwv": iwvm[alpha.index]})
    print("  month term exp(alpha) (c at zero vapour path):", seas.alpha.round(3).tolist())
    print(f"  corr(month term, IWV) = {np.corrcoef(alpha, seas.iwv)[0,1]:+.2f}, slope per g cm-2 = {np.polyfit(seas.iwv, seas.alpha, 1)[0]:+.3f}; raw c corr {np.corrcoef(D.groupby('month').c.first()[alpha.index], seas.iwv)[0,1]:+.2f}")
# same K fitted across months instead (seasonal), for comparison
mon = B.groupby("month").apply(lambda g: pd.Series(dict(y=np.average(g.y, weights=g.n), x_w=np.average(g.x_w, weights=g.n))))
print("seasonal K (across months, band-averaged):", np.round(np.polyfit(mon.x_w, mon.y, 1)[0], 3))
print("\nc by band, summer vs winter months (median over months):")
B["season"] = pd.PeriodIndex(B.month, freq="M").month.map(lambda m: "DJF" if m in (12, 1, 2) else "JJA" if m in (6, 7, 8) else "other")
print(B[B.season != "other"].pivot_table(index="band", columns="season", values=["c", "iwv"], aggfunc="median").round(3).to_string())
