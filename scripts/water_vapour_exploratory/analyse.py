import numpy as np
import pandas as pd
from cl61_calibration import config
from cl61_calibration.calibration import monthly as mo
from cl61_calibration.validation.stage4 import run_config, vconfig
from cl61_calibration.water_vapour.analysis import read_profiles

import os
SITE = os.environ.get("CL61_SITE", "hyytiala")
pd.set_option("display.width", 220)
SD = config.data_root() / "results/water_vapour/exploratory"
P = read_profiles(SITE)
R = pd.read_csv(f"{SD}/below_cloud_{SITE}.csv")
assert np.allclose(R.time, P.datetime.astype("int64") / 1e9)
P = pd.concat([P, R.drop(columns="time")], axis=1)
env = mo.load_envelope(run_config("result_v1", vconfig()), SITE)
_grid = mo.c_grid(run_config("result_v1", vconfig()))
cm = {m: mo.fit(g, env, _grid)[0] for m, g in P.groupby("month")}  # envelope v1.0, no correction
P["c"] = P.month.map(cm)
P["r"] = P.etaS / (P.c * mo.envelope_mid(P, env))
wv = config.load("water_vapour")["hopkin"]
P["x_w"] = -np.log(1 - wv["a"] * P.iwv ** wv["b"])        # two-way WV optical depth, Hopkin K=1
mol = 1.72e-7 * 8500 * (1 - np.exp(-(P.top_150 + 50) / 8500))  # molecular beta integral 0..top
P["B_a"] = P.c * P.B_150 - mol                               # aerosol backscatter integral (true scale)
P["x_a"] = 2 * P.B_a                                          # 2 tau_a = S_a * x_a
P["hb"] = pd.cut(P.height, [500, 1000, 1500, 2500, 4000, 5000])
ok = P.r.notna() & P.B_a.notna() & np.isfinite(P.x_w)
clean = ok & (P.beta_max_below < 3e-6)
print(f"profiles {ok.sum()}, without strong scatterers below (beta_max < 3e-6) {clean.sum()} ({clean.sum()/ok.sum():.1%})")
D = P[clean].copy()
print("\naerosol integral B_a (sr-1) and implied two-way transmission with S_a = 40 sr, by cloud height:")
g = D.groupby("hb", observed=True)
print(pd.DataFrame({
    "n": g.size(),
    "B_a_median": g.B_a.median(),
    "T2_aer_S40_median": g.x_a.median().map(lambda x: np.exp(-40 * x)),
    "T2_wv_hopkin_median": g.x_w.median().map(lambda x: np.exp(-x)),
    "r_median": g.r.median(),
}).to_string(float_format="%.4g"))

def ols(y, X, names):
    X = np.column_stack([np.ones(len(y)), *X])
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ b
    s2 = res @ res / (len(y) - X.shape[1])
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    return pd.DataFrame({"coef": b, "se": se}, index=["const", *names])

y = np.log(D.r.to_numpy())
print("\nper profile: ln r = const + K * x_w + S_a * x_a   (K: Hopkin strength; S_a: aerosol lidar ratio, sr)")
print(ols(y, [D.x_w, D.x_a], ["K", "S_a"]).to_string(float_format="%.4g"))
print("\nsame, each alone:")
print(ols(y, [D.x_w], ["K"]).to_string(float_format="%.4g"))
print(ols(y, [D.x_a], ["S_a"]).to_string(float_format="%.4g"))
# with height-band fixed effects
H = pd.get_dummies(D.hb, drop_first=True).astype(float)
print("\nwith height-band fixed effects:")
print(ols(y, [D.x_w, D.x_a, *[H[c] for c in H]], ["K", "S_a", *[str(c) for c in H]]).iloc[:3].to_string(float_format="%.4g"))
print("\ncorrelations (per profile):")
print(D[["r", "x_w", "x_a", "height"]].corr(method="spearman").round(3).to_string())

# stratified: 0.5-1.5 km, IWV terciles x B_a quartiles
L = D[(D.height >= 500) & (D.height < 1500)].copy()
L["iwv_bin"] = pd.qcut(L.iwv, 3, labels=["dry", "mid", "humid"])
L["Ba_bin"] = pd.qcut(L.B_a, 4, labels=["Ba Q1", "Q2", "Q3", "Ba Q4"])
print("\n0.5-1.5 km: median r by IWV tercile (rows) and aerosol-integral quartile (columns)")
print(L.pivot_table(index="iwv_bin", columns="Ba_bin", values="r", aggfunc="median", observed=True).round(3).to_string())
print(L.pivot_table(index="iwv_bin", columns="Ba_bin", values="B_a", aggfunc="median", observed=True).map(lambda v: f"{v:.2e}").to_string())

# monthly
mon = D.groupby("month").agg(c=("c", "first"), iwv=("iwv", "median"), B_a=("B_a", "median"), height=("height", "median"))
print("\nmonthly: corr of c with IWV, B_a, height")
print(mon.corr().round(2).c.to_string())
Xm = ols(np.log(mon.c.to_numpy()), [(-np.log(1 - wv["a"] * mon.iwv ** wv["b"])), 2 * mon.B_a], ["K", "S_a"])
print(Xm.to_string(float_format="%.4g"))
