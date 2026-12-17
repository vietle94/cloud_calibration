"""Slides (PDF, 16:9) that show step by step how c is found for one month.

Everything is calculated with the functions of the monthly calibration
(calibration/monthly.py) from the saved month file, the daily files and the configured
envelope; the numbers on the slides are those of that month. Stops if c differs from the
saved monthly result.

Output: DATA_ROOT/results/figures/example_<site>_<YYYY-MM>.pdf (config/figures.yaml
`example_month`)

Usage:
    python -m cl61_calibration.visualization.example_month hyytiala 2024-06
"""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from matplotlib.ticker import FixedLocator  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.calibration import monthly as mo  # noqa: E402
from cl61_calibration.calibration import profiles as pr  # noqa: E402
from cl61_calibration.data.download import daily_path  # noqa: E402
from cl61_calibration.multiscatter import adiabatic as ad  # noqa: E402
from cl61_calibration.multiscatter.runner import apparent_backscatter  # noqa: E402
from cl61_calibration.multiscatter.sensitivity import instrument  # noqa: E402

BLUE, ORANGE, GREEN = "#257de0", "#f47230", "#00a37f"
PURPLE = "#7b4fc9"
INK, MUTED, GREY, LIGHT = "#191919", "#5c5c5c", "#b3b3b3", "#e6e6e6"
CLOUD = LinearSegmentedColormap.from_list("c", ["#ffffff", "#bcd8f7", BLUE, "#0b2f5c"])
STYLE = {
    "font.family": ["Lato", "DejaVu Sans"],
    "font.size": 15,
    "axes.edgecolor": MUTED,
    "axes.labelcolor": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": LIGHT,
    "pdf.fonttype": 42,
}
NAMES = {
    "hyytiala": "Hyytiälä",
    "vehmasmaki": "Vehmasmäki",
    "kenttarova": "Kenttärova",
    "lindenberg": "Lindenberg",
}


def load(site, month) -> dict:
    """Every quantity on the slides, from the functions of the monthly calibration."""
    cfg = config.load("calibration")
    x = config.load("figures")["example_month"]
    df = pr.read_month(pr.month_path(site, month))
    good = mo.prepare(df, cfg)
    cand = mo.candidates(good, cfg)
    shape = cand[mo.shape_tests(cand, cfg)]
    sel, *_ = mo.select(cand, month, site, cfg)
    e = mo.load_envelope(cfg, site)
    grid = mo.c_grid(cfg)
    c, f_max = mo.fit(sel, e, grid)
    res = pd.read_csv(
        config.data_root()
        / "results/calibration"
        / site
        / f"{site}_monthly_{mo.method(cfg).replace('_', '-')}_{mo.variant(cfg)}.csv"
    )
    res = res[res.month == str(month)].iloc[0]
    if abs(res.c - c) > 1e-6 or int(res.n_profiles) != len(sel):
        raise RuntimeError(f"c = {c}, {len(sel)} profiles; saved: {res.c}")
    lower, upper = mo.envelope_bounds(sel, e)
    a, b = mo.c_bounds(sel, e)
    nmin = cfg["fit"]["daily_min_profiles"]
    daily = [
        (day, mo.fit(g, e, grid)[0], len(g))
        for day, g in sel.groupby(sel.datetime.dt.floor("D"))
        if len(g) >= nmin
    ]
    s = sel.assign(lower=lower, upper=upper, a=a, b=b)
    day = month.start_time + pd.Timedelta(days=x["day"] - 1)
    of_day = s[s.datetime.dt.floor("D") == day]
    typical = of_day.loc[(of_day.etaS - s.etaS.median()).abs().idxmin()]
    return dict(
        site=site,
        name=NAMES.get(site, site.capitalize()),
        month=month,
        cfg=cfg,
        x=x,
        n_all=len(df),
        n_cand=len(cand),
        n_shape=len(shape),
        sel=s,
        c=c,
        f_max=f_max,
        grid=grid,
        F=mo.fraction_inside(a, b, grid),
        res=res,
        envelope=e,
        daily=pd.DataFrame(daily, columns=["day", "c", "n"]),
        nmin=nmin,
        day=day,
        typical=typical,
    )


def inside(d, c) -> np.ndarray:
    return ((d["sel"].a <= c) & (d["sel"].b >= c)).to_numpy()


def slide(d, n, title, sub=None):
    fig = plt.figure(figsize=(13.333, 7.5))
    fig.text(0.05, 0.925, title, fontsize=27, weight="bold", color=INK, va="center")
    if sub:
        fig.text(0.05, 0.862, sub, fontsize=16, color=MUTED, va="center")
    fig.text(0.05, 0.028, f"{d['name']}, {d['month']:%B %Y}", fontsize=11, color=MUTED)
    fig.text(0.95, 0.028, str(n), fontsize=11, color=MUTED, ha="right")
    return fig


def band(d):
    """Envelope against height for drawing: the bounds for the month's typical adiabatic
    rate at each height (straight line through the profiles). The fit itself uses every
    profile's own rate."""
    s = d["sel"]
    h = np.linspace(s.height.min(), s.height.max(), 80)
    g = np.polyval(np.polyfit(s.height, s.gamma_ad, 1), h)
    lo, up = d["envelope"].bounds(h, g)
    return h / 1000, lo, up


def s_idea(d, n):
    fig = slide(
        d,
        n,
        "How the calibration factor c is found",
        f"Vaisala CL61 ceilometer, example month: {d['name']}, {d['month']:%B %Y}",
    )
    fig.text(
        0.05,
        0.73,
        "true signal  =  c  ×  measured signal",
        fontsize=30,
        color=BLUE,
        weight="bold",
    )
    fig.text(
        0.05,
        0.635,
        "A thick liquid cloud always returns nearly the same total signal. Theory gives that total,\n"
        "so the cloud itself can be used as the calibration target.",
        fontsize=18,
        color=INK,
        va="center",
        linespacing=1.5,
    )
    steps = [
        (
            "1  Measure",
            "Add up the signal of\neach cloud: one number,\nηS, per profile",
        ),
        ("2  Select", "Keep only liquid clouds\nthat block the beam\ncompletely"),
        ("3  Compare", "Simulate the same clouds:\nthe range that ηS\ncan have"),
        ("4  Fit", "Find the c that puts\nmost measured profiles\ninside that range"),
    ]
    for i, (h, t) in enumerate(steps):
        x = 0.05 + i * 0.232
        y = 0.44
        fig.add_artist(
            plt.Line2D([x, x + 0.205], [y, y], color=BLUE, lw=3, solid_capstyle="butt")
        )
        fig.text(x, y - 0.055, h, fontsize=22, weight="bold", color=INK, va="center")
        fig.text(x, y - 0.105, t, fontsize=17, color=INK, va="top", linespacing=1.45)
    return fig


def s_profile(d, n):
    p, cfg = d["typical"], d["cfg"]
    fig = slide(d, n, "Each cloud profile gives one number: ηS")
    with netCDF4.Dataset(daily_path(d["site"], d["day"])) as nc:
        t = pd.to_datetime(np.asarray(nc["time"][:]), unit="s")
        i = int(np.argmin(np.abs(t - p.datetime)))
        beta = np.ma.filled(nc["beta_att"][i], np.nan).astype(float)
        rng = np.asarray(nc["range"][:], float)
    gate = cfg["profiles"]["gate_m"]
    k = int(np.argmin(np.abs(rng - p.beta_peak_range)))
    ok = beta > cfg["profiles"]["cloud_integration"]["peak_fraction"] * beta[k]
    i0 = k - int(np.argmin(ok[k::-1])) + 1
    i1 = k + int(np.argmin(ok[k:])) - 1
    total = beta[i0 : i1 + 1].sum() * gate
    if abs(1 / (2 * total) / p.etaS - 1) > 1e-3:
        raise RuntimeError("the example profile's sum differs from the saved etaS")
    ax = fig.add_axes([0.08, 0.13, 0.40, 0.70])
    z, y = rng / 1000, beta * 1e4
    ax.plot(y, z, color=INK, lw=1.6)
    g = slice(i0, i1 + 1)
    ax.fill_betweenx(z[g], 0, y[g], color=BLUE, alpha=0.35, lw=0)
    mid = p.beta_peak_range / 1000
    ax.set_ylim(mid - 0.45, mid + 0.45)
    ax.set_xlim(left=min(0, np.nanmin(y[np.abs(z - mid) < 0.45])))
    ax.set_xlabel("measured backscatter (10⁻⁴ m⁻¹ sr⁻¹)")
    ax.set_ylabel("height (km)")
    ax.annotate(
        "cloud: every height where the\nsignal is above 1 % of the peak",
        (0.35 * y[k], z[k] + 0.012),
        (0.36 * y[k], mid + 0.24),
        color=BLUE,
        fontsize=15,
        arrowprops=dict(arrowstyle="-", color=BLUE, lw=1.2),
    )
    ax.text(0.30 * y[k], mid + 0.40, f"{p.datetime:%-d %B %Y, %H:%M} UTC", color=MUTED)
    x = 0.55
    fig.text(x, 0.76, "Add up the signal in the cloud", fontsize=19, weight="bold")
    fig.text(x, 0.70, f"sum  =  Σ β Δr  =  {total:.4f} sr⁻¹", fontsize=20, color=BLUE)
    fig.text(x, 0.59, "Turn it into ηS", fontsize=19, weight="bold")
    fig.text(
        x,
        0.53,
        f"ηS  =  1 / (2 × sum)  =  {p.etaS:.1f} sr",
        fontsize=20,
        color=BLUE,
    )
    fig.text(
        x,
        0.42,
        "S  (lidar ratio): how much light the droplets remove\n"
        "     compared with how much they send back\n"
        "η  (multiple scattering): below 1, because some light\n"
        "     scattered forward still reaches the detector",
        fontsize=15.5,
        color=INK,
        va="top",
        linespacing=1.55,
    )
    fig.text(
        x,
        0.16,
        "Only valid if the cloud blocks the beam completely.",
        fontsize=15.5,
        color=MUTED,
    )
    return fig


def s_select(d, n):
    cfg, s = d["cfg"], d["sel"]
    fig = slide(
        d,
        n,
        f"Only clean, thick liquid clouds are used: {len(s):,} profiles",
        "No test depends on the size of the signal, so the choice does not depend on c",
    )
    with netCDF4.Dataset(daily_path(d["site"], d["day"])) as nc:
        t = pd.to_datetime(np.asarray(nc["time"][:]), unit="s")
        rng = np.asarray(nc["range"][:], float)
        beta = np.ma.filled(nc["beta_att"][:], np.nan).astype(float)
    ax = fig.add_axes([0.07, 0.185, 0.45, 0.545])
    im = ax.pcolormesh(
        t[::4],
        rng[::3] / 1000,
        np.clip(beta[::4, ::3], 1e-7, None).T,
        norm=LogNorm(1e-7, 3e-4),
        cmap=CLOUD,
        shading="nearest",
        rasterized=True,
    )
    ax.grid(False)
    ax.set_ylim(0, 5)
    ax.set_xlim(d["day"], d["day"] + pd.Timedelta(days=1))
    ax.set_ylabel("height (km)")
    ax.tick_params(labelbottom=False)
    ax.set_title(
        f"{d['day']:%-d %B}: backscatter (m⁻¹ sr⁻¹)", loc="left", fontsize=15, color=INK
    )
    cax = ax.inset_axes([0.62, 1.03, 0.38, 0.03])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.ax.xaxis.set_ticks_position("top")
    cb.ax.tick_params(labelsize=10, length=2, pad=1)
    cb.ax.minorticks_off()
    cb.outline.set_visible(False)
    st = fig.add_axes([0.07, 0.135, 0.45, 0.035], sharex=ax)
    on = s.datetime[s.datetime.dt.floor("D") == d["day"]]
    st.vlines(on, 0, 1, color=ORANGE, lw=0.6)
    st.set_yticks([])
    st.grid(False)
    st.set_ylim(0, 1)
    st.xaxis.set_major_locator(mdates.HourLocator(byhour=range(0, 24, 4)))
    st.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    fig.text(
        0.07,
        0.072,
        "orange: profiles used that day (time in UTC)",
        fontsize=13,
        color=ORANGE,
    )
    q = cfg["selection"]["scale_free"]
    rows = [
        (d["n_all"], "all profiles of the month", ""),
        (
            d["n_cand"],
            "one strong cloud",
            f"{q['height_min_m'] / 1000:g}–{q['height_max_m'] / 1000:g} km high, more than "
            f"{100 * q['cloud_beta_percent_min']:.0f} % of the signal",
        ),
        (
            d["n_shape"],
            "a single liquid layer",
            "right shape, low depolarisation, no second layer",
        ),
        (len(s), "beam fully blocked", "depolarisation high enough at the cloud top"),
    ]
    bx = fig.add_axes([0.585, 0.12, 0.37, 0.64])
    bx.axis("off")
    bx.set_xlim(0, 1)
    bx.set_ylim(4, 0)
    for i, (k, h, t2) in enumerate(rows):
        last = i == len(rows) - 1
        bx.text(0, i + 0.18, h, fontsize=18, weight="bold", color=INK, va="center")
        bx.text(
            1,
            i + 0.18,
            f"{k:,}",
            fontsize=18,
            weight="bold",
            ha="right",
            va="center",
            color=ORANGE if last else INK,
        )
        bx.barh(i + 0.42, 1, 0.13, color=LIGHT)
        bx.barh(i + 0.42, k / d["n_all"], 0.13, color=ORANGE if last else GREY)
        bx.text(0, i + 0.63, t2, fontsize=14, color=MUTED, va="center")
    return fig


def s_theory(d, n):
    fig = slide(d, n, "Theory says which values ηS can have")
    z, lo, up = band(d)
    ax = fig.add_axes([0.08, 0.13, 0.42, 0.70])
    ax.fill_betweenx(z, lo, up, color=GREEN, alpha=0.25, lw=0)
    ax.plot(lo, z, color=GREEN, lw=2.2)
    ax.plot(up, z, color=GREEN, lw=2.2)
    ax.set_xlim(8, 22)
    ax.set_ylim(0, 4.5)
    ax.set_xlabel("ηS (sr)")
    ax.set_ylabel("cloud height (km)")
    j = len(z) // 2
    ax.text(
        lo[j] - 0.4, z[j], "few, large\ndroplets", ha="right", color=GREEN, va="center"
    )
    ax.text(up[j] + 0.4, z[j], "small\ndroplets", ha="left", color=GREEN, va="center")
    a = config.load("multiscatter")["adiabatic"]
    kind = mo.site_config(d["site"])["site_type"]
    nr, kind = a["site_types"][kind], kind.replace("_", " ")
    r = a["r_eff_100_um"]
    x = 0.56
    fig.text(x, 0.78, "Simulate many realistic clouds", fontsize=19, weight="bold")
    fig.text(
        x,
        0.735,
        f"•  {nr[0]:g} to {nr[1]:g} droplets per cm³ ({kind})\n"
        f"•  droplet radius {r[0]:g} to {r[1]:g} µm, 100 m above cloud base\n"
        "•  no more liquid water than rising air can produce\n"
        "•  the CL61's own beam and field of view",
        fontsize=16,
        va="top",
        linespacing=1.65,
    )
    fig.text(x, 0.45, "The green band holds all of them", fontsize=19, weight="bold")
    fig.text(
        x,
        0.405,
        "It leans to the left with height: the beam is wider\n"
        "there, so more of the light scattered forward comes\n"
        "back to the detector, and ηS is lower.",
        fontsize=16,
        va="top",
        linespacing=1.55,
    )
    fig.text(
        x,
        0.15,
        "Simulated with Multiscatter. The band shown is typical for\n"
        "the month; each profile has its own, from its temperature\nand pressure.",
        fontsize=13,
        color=MUTED,
        va="center",
        linespacing=1.4,
    )
    return fig


def clouds_at(m, alg, site_type, height_m, g_ad) -> dict:
    """The simulated clouds that make the band at the look-up table height nearest to
    height_m: per droplet number, r_eff 100 m above the base and eta*S (within the
    nominal limits), and the two clouds with the lowest and highest eta*S.
    g_ad: adiabatic rate, or a function of the height that gives it."""
    a = m["adiabatic"]
    h, ns, lapses, v = ad.read_lut(ad.lut_path(m, alg))
    i = int(np.argmin(np.abs(h - height_m)))
    g_ad = float(g_ad(h[i]) if callable(g_ad) else g_ad)
    n0, n1 = a["site_types"][site_type]
    ref = a["r_eff_ref_height_m"]
    curves, points = {}, []
    for j in np.flatnonzero((ns >= n0) & (ns <= n1)):
        lo, hi = ad.lapse_for_r_eff(ns[j], a["r_eff_100_um"], a["mu"], ref)
        hi = min(hi, a["r_eff_100_lapse_cap"] * g_ad)
        x = np.unique(np.r_[lo, lapses[(lapses > lo) & (lapses < hi)], hi])
        y = np.array([ad._interp_log(lapses, v[i, j], q) for q in x])
        r = (x / ad.lapse_for_r_eff(ns[j], 1.0, a["mu"], ref)) ** (1 / 3)
        curves[ns[j]] = (r, y)
        points += list(zip(y, np.full(len(x), ns[j]), x, r, strict=True))
    return dict(
        m=m,
        alg=alg,
        height=h[i],
        n_heights=len(h),
        runs=int(np.isfinite(v).sum()),
        g_ad=g_ad,
        curves=curves,
        low=min(points),
        high=max(points),
    )


def check_band(e, lower, upper):
    if abs(e["low"][0] / lower - 1) > 5e-3 or abs(e["high"][0] / upper - 1) > 5e-3:
        raise RuntimeError("the simulated clouds do not give the saved band")


def eta_s_curves(d, height_m) -> dict:
    """clouds_at for the month's site, with its typical adiabatic rate at the height."""
    sel = d["sel"]
    line = np.polyfit(sel.height, sel.gamma_ad, 1)
    e = clouds_at(
        config.load("multiscatter"),
        d["cfg"]["fit"]["adiabatic"]["algorithm"],
        mo.site_config(d["site"])["site_type"],
        height_m,
        lambda h: np.polyval(line, h),
    )
    b = d["envelope"].bounds(np.array([e["height"]]), np.array([e["g_ad"]]))
    check_band(e, float(b[0][0]), float(b[1][0]))
    return e


def single_scattering(layers, gate) -> np.ndarray:
    """Backscatter per gate if light is scattered only once (exact gate averages)."""
    ext, _, s = layers[:3]
    tau = np.r_[0, np.cumsum(ext * gate)[:-1]]
    return np.exp(-2 * tau) * (1 - np.exp(-2 * ext * gate)) / (2 * s * gate)


def simulate(e, cloud) -> dict:
    """One model cloud: height above base (m), r_eff (um), apparent backscatter from
    Multiscatter and from single scattering alone, and the eta*S of both."""
    m, (_, n, lapse, _) = e["m"], cloud
    a = m["adiabatic"]
    inst = instrument(m)
    table = ad.cached_mie_table(m)
    k = ad.refinement(n, lapse, table, m, e["alg"])
    gate = m["grid"]["gate_m"] / k
    layers = ad.cloud_layers(n, lapse, gate, a["optical_depth_max"], table, a["mu"])
    ext, r_eff, s = layers[:3]
    text = ad.input_text(
        inst,
        e["height"],
        layers,
        gate,
        m["multiscatter"]["wide_angle"],
        a["clear_gates_below_base"] * k,
    )
    binary = config.REPO_ROOT / m["multiscatter"]["binary"]
    b = apparent_backscatter(binary, text, tuple(a["algorithms"][e["alg"]]))[
        -len(ext) :
    ]
    single = single_scattering(layers, gate)
    return dict(
        z=(np.arange(len(ext)) + 0.5) * gate,
        r_eff=r_eff * 1e6,
        ext=ext,
        s=s,
        gate=gate,
        beta=b,
        single=single,
        eta_s=1 / (2 * b.sum() * gate),
        eta_s_single=1 / (2 * single.sum() * gate),
    )


def s_band(d, n):
    e = eta_s_curves(d, d["sel"].height.median())
    a, inst = e["m"]["adiabatic"], e["m"]["instrument"]
    big, small = e["low"], e["high"]
    sb, ss = simulate(e, big), simulate(e, small)
    for q, c in ((sb, big), (ss, small)):
        if abs(q["eta_s"] / c[0] - 1) > 0.01:
            raise RuntimeError("the simulated cloud differs from the look-up table")
    fig = slide(
        d,
        n,
        "How the band was made: simulate many clouds, keep the extremes",
        f"Two of the simulated clouds, with their base at {e['height'] / 1000:.1f} km:",
    )
    cb, cs = PURPLE, ORANGE
    fig.text(
        0.50, 0.862, "large droplets", fontsize=16, weight="bold", color=cb, va="center"
    )
    fig.text(
        0.625,
        0.862,
        "small droplets",
        fontsize=16,
        weight="bold",
        color=cs,
        va="center",
    )
    w, x0, step = 0.168, 0.088, 0.232
    axs = [fig.add_axes([x0 + i * step, 0.43, w, 0.30]) for i in range(4)]
    heads = [
        "1  Build the cloud",
        "2  Optics of the droplets",
        "3  Send in the laser",
        "4  Keep the extremes",
    ]
    r0, r1 = a["r_eff_100_um"]
    ns = list(e["curves"])
    table = ad.cached_mie_table(e["m"])
    texts = [
        "Droplet number N is constant with\n"
        "height; liquid water grows steadily\n"
        "from the cloud base, as in rising air.\n"
        "So the droplets grow upwards.\n"
        "Here N = "
        + (
            f"{big[1]:g} per cm³ in both."
            if big[1] == small[1]
            else f"{big[1]:g} and {small[1]:g} per cm³."
        ),
        "Mie theory gives the lidar ratio S\n"
        f"of water droplets at {inst['wavelength_m'] * 1e9:.2f} nm.\n"
        "It is nearly constant, except for very\n"
        "small droplets. These occur only\n"
        "near the cloud base.",
        "Multiscatter follows the light with\n"
        "the CL61's beam and field of view.\n"
        "Scattered light that stays in view\n"
        "adds signal (shaded) and lowers ηS\n"
        f"from {sb['eta_s_single']:.1f} to {sb['eta_s']:.1f} sr for this cloud.",
        f"Repeat for N = {ns[0]:g} to {ns[-1]:g} per cm³ and\n"
        f"droplet radii from {r0:g} µm up to the limit\n"
        "set by the water that rising air can\n"
        "hold. The lowest and highest ηS are\n"
        "the edges of the band at this height.",
    ]
    for i, ax in enumerate(axs):
        ax.tick_params(labelsize=11.5)
        fig.text(
            x0 + i * step - 0.038,
            0.775,
            heads[i],
            fontsize=17,
            weight="bold",
            va="center",
        )
        fig.text(
            x0 + i * step - 0.038,
            0.325,
            texts[i],
            fontsize=13,
            va="top",
            linespacing=1.5,
        )
    a1, a2, a3, a4 = axs
    top = 200
    for q, col in ((sb, cb), (ss, cs)):
        k = q["z"] <= top
        a1.plot(q["r_eff"][k], q["z"][k], color=col, lw=2.4)
    a1.axhline(a["r_eff_ref_height_m"], color=MUTED, lw=1, ls=(0, (4, 3)))
    a1.set_ylim(0, top)
    a1.set_xlim(left=0)
    a1.set_xlabel("droplet radius (µm)", fontsize=12.5)
    a1.set_ylabel("height above cloud base (m)", fontsize=12.5)
    a2.plot(table.r_eff_m * 1e6, table.lidar_ratio_sr, color=INK, lw=2)
    a2.set_xscale("log")
    a2.set_xlim(0.3, 20)
    a2.set_xticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])
    a2.minorticks_off()
    a2.set_ylim(0, 150)
    a2.set_xlabel("droplet radius (µm)", fontsize=12.5)
    a2.set_ylabel("lidar ratio S (sr)", fontsize=12.5)
    for c, col in ((big, cb), (small, cs)):
        a2.plot(
            c[3],
            np.interp(c[3], table.r_eff_m * 1e6, table.lidar_ratio_sr),
            "o",
            ms=8,
            color=col,
        )
    y1 = 1e4
    k = sb["z"] <= 250
    a3.plot(sb["single"][k] * y1, sb["z"][k], color=MUTED, lw=1.8, ls=(0, (4, 2)))
    a3.plot(sb["beta"][k] * y1, sb["z"][k], color=cb, lw=2.4)
    a3.fill_betweenx(
        sb["z"][k], sb["single"][k] * y1, sb["beta"][k] * y1, color=cb, alpha=0.25, lw=0
    )
    a3.set_ylim(0, 250)
    a3.set_xlim(left=0)
    a3.set_xlabel("backscatter (10⁻⁴ m⁻¹ sr⁻¹)", fontsize=12.5)
    a3.set_ylabel("height above cloud base (m)", fontsize=12.5)
    a3.text(
        0.98,
        0.95,
        "solid: all light\ndashed: scattered once",
        transform=a3.transAxes,
        ha="right",
        va="top",
        fontsize=11.5,
        color=MUTED,
    )
    tones = plt.get_cmap("Greys")(np.linspace(0.35, 0.85, len(ns)))
    for (r, y), col in zip(e["curves"].values(), tones, strict=True):
        a4.plot(r, y, color=col, lw=1.6)
    for nn, dx, dy in ((ns[0], 0.3, 0.1), (ns[-1], -0.1, -0.3)):
        r, y = e["curves"][nn]
        k = len(r) // 2 if nn == ns[0] else -1
        a4.text(
            r[k] + dx,
            y[k] + dy,
            f"N = {nn:g}",
            fontsize=11,
            color=INK,
            va="center",
            ha="left" if dx > 0 else "center",
        )
    a4.axhspan(big[0], small[0], color=GREEN, alpha=0.12, lw=0)
    for c, col in ((big, cb), (small, cs)):
        a4.axhline(c[0], color=GREEN, lw=1.8)
        a4.plot(c[3], c[0], "o", ms=9, color=col, zorder=5)
    pad = 0.25 * (small[0] - big[0])
    a4.set_ylim(big[0] - pad, small[0] + 1.3 * pad)
    a4.set_xlabel("droplet radius 100 m above base (µm)", fontsize=12.5)
    a4.set_ylabel("ηS (sr)", fontsize=12.5)
    a4.text(
        0.98,
        0.97,
        "one line per N",
        transform=a4.transAxes,
        ha="right",
        va="top",
        fontsize=11,
        color=MUTED,
    )
    fig.text(
        0.05,
        0.095,
        f"ηS = 1 / (2 × area under the solid curve in 3). Repeated at {e['n_heights']} heights from 0.5 to 10 km: {e['runs']:,} simulations for all cloud types.\n"
        f"Beam half-width {inst['divergence_rad'] * 1e3:.3f} mrad, field-of-view half-width {inst['fov_half_width_rad'] * 1e3:.2f} mrad.",
        fontsize=12.5,
        color=MUTED,
        va="center",
    )
    return fig


def scatter(ax, d, c, size=3):
    s, k = d["sel"], inside(d, c)
    lim = d["x"]["etaS_range"]
    z, lo, up = band(d)
    y = s.height / 1000
    ax.plot(s.etaS[~k] / c, y[~k], ".", ms=size, color=GREY, mew=0, rasterized=True)
    ax.plot(s.etaS[k] / c, y[k], ".", ms=size, color=BLUE, mew=0, rasterized=True)
    ax.plot(lo, z, color=GREEN, lw=2.2)
    ax.plot(up, z, color=GREEN, lw=2.2)
    ax.set_xlim(lim)
    ax.set_ylim(0, 4.5)
    return k.mean()


def s_before(d, n):
    k = inside(d, 1.0).mean()
    above = (d["sel"].etaS > d["sel"].upper).mean()
    fig = slide(
        d,
        n,
        "Without calibration, most clouds do not fit the theory",
        f"Each dot is one of the {len(d['sel']):,} selected profiles",
    )
    ax = fig.add_axes([0.08, 0.13, 0.48, 0.68])
    scatter(ax, d, 1.0, 4)
    ax.set_xlabel("measured ηS (sr)")
    ax.set_ylabel("cloud height (km)")
    z, lo, up = band(d)
    ax.text(
        (lo[-1] + up[-1]) / 2,
        z[-1] + 0.06,
        "theory",
        color=GREEN,
        weight="bold",
        ha="center",
    )
    x = 0.62
    fig.text(x, 0.70, f"{100 * k:.0f} %", fontsize=44, weight="bold", color=BLUE)
    fig.text(x, 0.65, "of the profiles lie inside the theory band", fontsize=17)
    fig.text(x, 0.51, f"{100 * above:.0f} %", fontsize=44, weight="bold", color=MUTED)
    fig.text(x, 0.46, "lie to the right: their ηS is too high", fontsize=17)
    fig.text(
        x,
        0.36,
        "Too high an ηS means too weak a signal.\n"
        "Multiplying the signal by c divides ηS by c,\n"
        "which moves every dot to the left.",
        fontsize=17,
        va="top",
        linespacing=1.55,
    )
    far = (d["sel"].etaS > d["x"]["etaS_range"][1]).mean()
    fig.text(
        x,
        0.115,
        f"{100 * far:.1f} % of the dots are beyond the axis.",
        fontsize=12,
        color=MUTED,
    )
    return fig


def s_try(d, n):
    x, c = d["x"], d["c"]
    fig = slide(
        d,
        n,
        f"The best c puts the most profiles inside the band: c = {c:.2f}",
        "The same profiles with their ηS divided by three values of c",
    )
    for i, (v, t) in enumerate(
        [(x["c_low"], "too low"), (c, "best"), (x["c_high"], "too high")]
    ):
        ax = fig.add_axes([0.07 + i * 0.307, 0.13, 0.27, 0.58])
        k = scatter(ax, d, v)
        ax.set_xlabel("ηS / c (sr)")
        if i == 0:
            ax.set_ylabel("cloud height (km)")
        else:
            ax.tick_params(labelleft=False)
        best = t == "best"
        ax.text(
            0,
            1.115,
            f"c = {v:.2f}  ({t})",
            transform=ax.transAxes,
            fontsize=19,
            weight="bold",
            color=INK,
            va="center",
        )
        ax.text(
            0,
            1.035,
            f"{100 * k:.0f} % inside",
            transform=ax.transAxes,
            fontsize=18,
            color=BLUE if best else MUTED,
            weight="bold" if best else "normal",
            va="center",
        )
    return fig


def s_curve(d, n):
    x, c, s = d["x"], d["c"], d["sel"]
    fig = slide(
        d,
        n,
        "The fit is a count: how many profiles accept each c?",
    )
    a1 = fig.add_axes([0.08, 0.50, 0.50, 0.33])
    a2 = fig.add_axes([0.08, 0.13, 0.50, 0.32], sharex=a1)
    q = s.sample(min(x["n_intervals"], len(s)), random_state=x["seed"]).sort_values("a")
    ok = ((q.a <= c) & (q.b >= c)).to_numpy()
    y = np.arange(len(q))
    a1.hlines(y[ok], q.a[ok], q.b[ok], color=BLUE, lw=1.8)
    a1.hlines(y[~ok], q.a[~ok], q.b[~ok], color=GREY, lw=1.8)
    a1.set_yticks([])
    a1.grid(axis="y", visible=False)
    a1.tick_params(labelbottom=False)
    a1.set_ylabel(f"{len(q)} example profiles")
    a2.plot(d["grid"], 100 * d["F"], color=INK, lw=2.4)
    a2.set_xlim(x["c_range"])
    a2.set_ylim(0, 100)
    a2.set_xlabel("calibration factor c")
    a2.set_ylabel("profiles inside (%)")
    for ax in (a1, a2):
        ax.axvline(c, color=BLUE, lw=1.4, ls=(0, (4, 3)), zorder=1)
    a2.plot(c, 100 * d["f_max"], "o", ms=10, color=BLUE, zorder=5)
    a2.text(
        c + 0.025,
        100 * d["f_max"] + 11,
        f"c = {c:.2f}:  {100 * d['f_max']:.0f} % inside",
        color=BLUE,
        weight="bold",
    )
    for v in (x["c_low"], x["c_high"]):
        f = 100 * inside(d, v).mean()
        a2.plot(v, f, "o", ms=8, color=MUTED, zorder=5)
        left = v < c
        a2.text(
            v + (-0.02 if left else 0.025),
            f + 4,
            f"{v:.2f}:  {f:.0f} %",
            color=MUTED,
            ha="right" if left else "left",
        )
    p = d["typical"]
    t = 0.64
    fig.text(t, 0.80, "Top: one line per profile", fontsize=19, weight="bold")
    fig.text(
        t,
        0.765,
        "Each line is the range of c that puts this\n"
        "profile inside the band, from\n"
        "ηS / upper limit to ηS / lower limit.",
        fontsize=16,
        va="top",
        linespacing=1.55,
    )
    fig.text(
        t,
        0.60,
        f"The profile from slide 2:\n"
        f"{p.etaS:.1f} / {p.upper:.1f} = {p.a:.2f}   to   {p.etaS:.1f} / {p.lower:.1f} = {p.b:.2f}",
        fontsize=16,
        color=BLUE,
        va="top",
        linespacing=1.55,
    )
    fig.text(t, 0.43, "Bottom: count the lines", fontsize=19, weight="bold")
    fig.text(
        t,
        0.395,
        f"For every c from {d['cfg']['fit']['c_min']:g} to {d['cfg']['fit']['c_max']:g} in steps of "
        f"{d['cfg']['fit']['c_step']:g},\n"
        f"count the share of all {len(s):,} profiles\nwhose range contains it. The highest point\nis the answer.",
        fontsize=16,
        va="top",
        linespacing=1.55,
    )
    fig.text(
        t,
        0.15,
        f"At the best c, {100 * (1 - d['f_max']):.0f} % are still outside: {100 * (s.a > c).mean():.0f} % with ηS\ntoo high and {100 * (s.b < c).mean():.0f} % with ηS too low.",
        fontsize=13,
        color=MUTED,
        va="center",
        linespacing=1.4,
    )
    return fig


def s_result(d, n):
    r, c, y = d["res"], d["c"], d["daily"]
    fig = slide(
        d,
        n,
        f"Result for {d['month']:%B %Y}: c = {c:.2f}",
        "The same fit for single days shows how much c varies within the month",
    )
    ax = fig.add_axes([0.08, 0.13, 0.50, 0.68])
    sd = r.c_std_daily
    ax.axhspan(c - sd, c + sd, color=BLUE, alpha=0.12, lw=0)
    ax.axhline(c, color=BLUE, lw=2)
    ax.plot(y.day, y.c, "o", ms=8, color=INK, zorder=3)
    m = d["month"]
    ax.set_xlim(m.start_time - pd.Timedelta(days=1), m.end_time + pd.Timedelta(days=1))
    pad = max(0.12, 1.25 * (y.c - c).abs().max())
    ax.set_ylim(c - pad, c + pad)
    ax.xaxis.set_major_locator(
        FixedLocator(
            [
                mdates.date2num(m.start_time) + k - 1
                for k in (1, 5, 10, 15, 20, 25, 30)
                if k <= m.days_in_month
            ]
        )
    )
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%-d"))
    ax.set_xlabel(f"day of {m:%B}")
    ax.set_ylabel("calibration factor c")
    ax.text(
        0.02,
        0.03,
        f"dots: c of single days (at least {d['nmin']} profiles)\nline: c of the month;  band: ± day-to-day spread",
        transform=ax.transAxes,
        va="bottom",
        color=MUTED,
        fontsize=13.5,
        linespacing=1.5,
    )
    x = 0.64
    for i, (big, text) in enumerate(
        [
            (
                f"± {sd:.2f}",
                f"day-to-day spread ({100 * sd / c:.0f} %): standard\ndeviation of the {int(r.n_days)} daily values",
            ),
            (f"± {r.c_sem_daily:.2f}", "standard error of the monthly value"),
            (
                f"{r.c_sys_min:.2f} – {r.c_sys_max:.2f}",
                "range of c when the assumptions behind\nthe theory band are changed",
            ),
        ]
    ):
        yy = 0.73 - i * 0.205
        fig.text(x, yy, big, fontsize=32, weight="bold", color=BLUE if i == 0 else INK)
        fig.text(x, yy - 0.022, text, fontsize=16, va="top", linespacing=1.45)
    fig.text(
        x,
        0.13,
        "Not corrected for water vapour, which can raise c\nin humid months.",
        fontsize=13,
        color=MUTED,
        va="center",
        linespacing=1.4,
    )
    return fig


SLIDES = [
    s_idea,
    s_profile,
    s_select,
    s_theory,
    s_band,
    s_before,
    s_try,
    s_curve,
    s_result,
]


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("site")
    p.add_argument("month", help="YYYY-MM")
    a = p.parse_args()
    d = load(a.site, pd.Period(a.month, "M"))
    out = config.data_root() / d["x"]["output"].format(site=a.site, month=a.month)
    with plt.rc_context(STYLE), config.atomic_path(out) as tmp:
        with PdfPages(
            tmp, metadata={"Title": f"How c is found: {d['name']}, {a.month}"}
        ) as pdf:
            for i, f in enumerate(SLIDES, 1):
                fig = f(d, i)
                pdf.savefig(fig, dpi=config.load("figures")["dpi"])
                plt.close(fig)
    print("saved", out)


if __name__ == "__main__":
    main()
