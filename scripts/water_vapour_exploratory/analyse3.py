import numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent
import pandas as pd
exec(open(HERE / "analyse2.py").read().split('print("within-month fixed effects')[0])
# water vapour fixed at HITRAN with the nominal CL61 line: ln(etaS*T2/mid)
D["y_raw"] = D.y
D["y"] = D.y_raw + np.log(D.T2_cl61)
print("median T2 HITRAN cl61:", D.T2_cl61.median().round(4))
print("\nwithin month, after HITRAN nominal correction:")
print(" aerosol only:", fe_ols(D, ["x_a300"]))
print(" aerosol + extra Hopkin term:", fe_ols(D, ["x_w", "x_a300"]))
print(" extra Hopkin only:", fe_ols(D, ["x_w"]))
for hb, d in D.groupby("hb", observed=True):
    if len(d) > 5000:
        print(f"  {hb}: n={len(d)} {fe_ols(d, ['x_w', 'x_a300'])}")

# monthly c refit: HITRAN nominal + aerosol with S_a; seasonal corr and height profile
grid = mo.c_grid(run_config("result_v1", vconfig()))
iwvm = D.groupby("month").iwv.median()
print("\nmonthly refit of c with HITRAN nominal + aerosol T2_a = exp(-S_a * x_a300):")
print(" S_a  c_mean  corr(c,IWV)  slope/IWV  etaS/(c mid) by height 0.5-1,1-1.5,1.5-2.5,2.5-4,4-5 km")
for S in (0, 20, 30, 45, 60):
    T = D.T2_cl61 * np.exp(-S * D.x_a300.clip(lower=0))
    d2 = D.assign(etaS=D.etaS * T)
    cs = {m: mo.fit(g, env, grid)[0] for m, g in d2.groupby("month")}
    c = pd.Series(cs)
    r = d2.etaS / (d2.month.map(c) * mo.envelope_mid(d2, env))
    hp = r.groupby(d2.hb, observed=True).median().round(3).tolist()
    print(f" {S:3d}  {c.mean():.3f}  {np.corrcoef(c, iwvm[c.index])[0,1]:+.2f}  {np.polyfit(iwvm[c.index], c, 1)[0]:+.3f}  {hp}")
