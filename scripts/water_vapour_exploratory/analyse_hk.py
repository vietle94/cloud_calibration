import numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent
import pandas as pd
exec(open(HERE / "analyse2.py").read().split('print("within-month fixed effects')[0])
H = pd.read_csv(config.data_root() / f"results/water_vapour/exploratory/{SITE}_hourly.csv", parse_dates=["time"])
H["hour"] = H.time.dt.floor("h")
H = H.drop_duplicates("hour").set_index("hour")
cols = ["internal_temperature", "laser_temperature", "transmitter_enclosure_temperature", "laser_power_percent", "internal_heater", "background_radiance", "window_condition"]
D["hour"] = D.datetime.dt.floor("h")
D = D.join(H[cols], on="hour")
print("profiles with housekeeping:", D.internal_temperature.notna().mean().round(3))
D = D[D.internal_temperature.notna()].copy()
D["T2h"] = D.T2_cl61

# monthly level
grid = mo.c_grid(run_config("result_v1", vconfig()))
mon = D.groupby("month").agg(iwv=("iwv", "median"), t_int=("internal_temperature", "median"),
    t_laser=("laser_temperature", "median"), t_tx=("transmitter_enclosure_temperature", "median"),
    laser_pw=("laser_power_percent", "median"), heater=("internal_heater", "mean"), c=("c", "first"))
print("\nmonthly medians:")
print(mon.round(2).to_string())
print("\nmonthly correlation with c (no correction):")
print(mon.corr().c.round(2).to_string())
print("\ncorrelation of IWV with instrument temperatures (monthly):", mon.corr().iwv.round(2)[["t_int", "t_laser", "t_tx"]].to_dict())

# within month and within day: y = ln(etaS/mid)
D["t_int"] = D.internal_temperature; D["t_las"] = D.laser_temperature; D["t_tx"] = D.transmitter_enclosure_temperature
D["day"] = D.datetime.dt.floor("D")
print("\nwithin-month fixed effects:")
for cs in (["t_int"], ["t_las"], ["t_tx"], ["x_w"], ["x_w", "t_int"], ["x_w", "x_a300", "t_int", "t_las"]):
    print(" ", fe_ols(D, cs))
print("within-day fixed effects:")
for cs in (["t_int"], ["x_w"], ["x_w", "t_int"], ["x_w", "x_a300", "t_int", "t_las"]):
    print(" ", fe_ols(D, cs, "day"))
print("\nwithin-day spearman corr of t_int with iwv:", D.assign(a=D.t_int - D.groupby('day').t_int.transform('mean'), b=D.iwv - D.groupby('day').iwv.transform('mean'))[["a", "b"]].corr("spearman").iloc[0, 1].round(2))
# low clouds only (little vapour path): does c follow t_int?
L = D[(D.height < 1000)]
print("\n0.5-1 km clouds, within month: ", fe_ols(L, ["x_w", "x_a300", "t_int"]))
# winter: heater months, compare residual vs t_int
W = D[D.datetime.dt.month.isin([11, 12, 1, 2, 3])]
print("winter (Nov-Mar), within month:", fe_ols(W, ["x_w", "t_int"]), "| t_int alone:", fe_ols(W, ["t_int"]))
S = D[D.datetime.dt.month.isin([6, 7, 8])]
print("summer (Jun-Aug), within month:", fe_ols(S, ["x_w", "t_int"]), "| t_int alone:", fe_ols(S, ["t_int"]))
