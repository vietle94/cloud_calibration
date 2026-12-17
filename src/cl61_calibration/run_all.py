"""Run the whole chain for many sites: download, model files, month files, climatology,
instrument events, monthly c, rolling c (Stage 6).

Every step is the module's own command line in a separate process, so a crash in one site
cannot stop the others: the error is logged and the next site starts. Finished daily, model
and month files are reused, so a run can be repeated or resumed at any time.

Periods come from the inventory (data/sites.py), up to run.end_date, or with --pilot from
config/all_sites.yaml `pilot`.

Logs:   DATA_ROOT/logs/run_all_<site>.log (full output of every step)
Output: DATA_ROOT/results/sites/run_all[_pilot].csv (one row per site and step of this run)

Usage:
    python -m cl61_calibration.run_all [site ...] [--pilot] [--steps STEP ...]
"""

import argparse
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

from cl61_calibration import config
from cl61_calibration.data import sites as inventory


def periods(cfg, pilot: bool) -> dict:
    """{site: (first day, last day)}"""
    if pilot:
        return {
            s: (pd.Timestamp(a), pd.Timestamp(b)) for s, (a, b) in cfg["pilot"].items()
        }
    end = pd.Timestamp(cfg["run"]["end_date"])
    d = inventory.read_days()
    d["date"] = pd.to_datetime(d.date)
    g = d[d.date <= end].groupby("site").date
    return {s: (a, b) for s, a, b in zip(g.min().index, g.min(), g.max(), strict=True)}


def commands(site, step, start, end, cfg) -> list[list[str]]:
    """Module command lines of one step (several: run in parallel)."""
    days = [f"{start:%Y-%m-%d}", f"{end:%Y-%m-%d}"]
    months = [str(m) for m in pd.period_range(start, end, freq="M")]
    p = "cl61_calibration"
    if step == "climatology" and site in cfg["run"]["frozen_climatology"]:
        return []
    return {
        "download": [[f"{p}.data.download", site, *days]],
        "model": [[f"{p}.data.model", site, *days]],
        "profiles": [[f"{p}.calibration.profiles", site, m] for m in months],
        "climatology": [[f"{p}.calibration.climatology", site]],
        "events": [[f"{p}.data.events", site, *days]],
        "monthly": [[f"{p}.calibration.monthly", site, *months]],
        "rolling": [[f"{p}.calibration.rolling", site, *days]],
    }[step]


def run_step(site, step, start, end, cfg, log) -> dict:
    t0 = time.time()

    def one(cmd):
        return subprocess.run(
            [sys.executable, "-m", *cmd],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )

    cmds = commands(site, step, start, end, cfg)
    with ThreadPoolExecutor(cfg["run"]["month_workers"]) as ex:
        res = list(ex.map(one, cmds))
    with open(log, "a") as f:
        for cmd, r in zip(cmds, res, strict=True):
            f.write(f"\n=== {pd.Timestamp.now():%Y-%m-%d %H:%M:%S} {' '.join(cmd)}\n")
            f.write(r.stdout)
    bad = [r for r in res if r.returncode]
    status = "failed" if bad else ("ok" if cmds else "skipped")
    if (
        step == "download"
        and not bad
        and not re.search(r"; 0 unreadable; 0 not written", res[0].stdout)
    ):
        status = (
            "incomplete"  # some days missing: the rest goes on; rerun to retry them
        )
    last = (bad or res)[-1].stdout.strip().splitlines()[-1:] if res else []
    return dict(
        site=site,
        step=step,
        status=status,
        seconds=round(time.time() - t0),
        message=last[0][:300] if last else "",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("sites", nargs="*", help="default: all")
    p.add_argument("--pilot", action="store_true", help="the pilot periods only")
    p.add_argument("--steps", nargs="+", help="default: config run.steps")
    a = p.parse_args()
    cfg = config.load("all_sites")
    root = config.data_root()
    (root / "logs").mkdir(parents=True, exist_ok=True)
    per = periods(cfg, a.pilot)
    steps = a.steps or cfg["run"]["steps"]
    unknown = (set(a.sites) - set(per)) | (set(steps) - set(cfg["run"]["steps"]))
    if unknown:
        p.error(f"unknown site or step: {sorted(unknown)}")
    rows = []
    for site in a.sites or per:
        start, end = per[site]
        print(f"{site} {start:%Y-%m-%d} to {end:%Y-%m-%d}", flush=True)
        if not config.site_file(site).exists():
            rows.append(
                dict(
                    site=site, step="config", status="failed", message="no site config"
                )
            )
            print("  no site config", flush=True)
            continue
        for step in steps:
            r = run_step(
                site, step, start, end, cfg, root / "logs" / f"run_all_{site}.log"
            )
            rows.append(r)
            print(
                f"  {step:12s} {r['status']:8s} {r['seconds']:6d} s  {r['message']}",
                flush=True,
            )
            if r["status"] == "failed":
                break  # later steps need this one; go on with the next site
    out = inventory.out_dir(cfg) / f"run_all{'_pilot' if a.pilot else ''}.csv"
    with config.atomic_path(out) as tmp:
        pd.DataFrame(rows).to_csv(tmp, index=False)
    failed = [f"{r['site']} ({r['step']})" for r in rows if r["status"] == "failed"]
    print("failed:", ", ".join(failed) or "none")
    part = [r["site"] for r in rows if r["status"] == "incomplete"]
    print("days missing or unreadable (see logs):", ", ".join(part) or "none")


if __name__ == "__main__":
    main()
