"""Slides (PDF, 16:9) that explain step by step how the eta*S envelope (v2.2) is made:
the model cloud (droplet number, liquid water lapse rate), the adiabatic limit, the droplet
size limits, Mie optics, Multiscatter, and the minimum and maximum over all clouds.

Curves and numbers come from the functions, settings and saved tables of the envelope
itself (multiscatter/, config/multiscatter.yaml). Stops if the example clouds do not give
the saved envelope. Example conditions: config/figures.yaml `envelope_slides`.

Usage:
    python -m cl61_calibration.visualization.envelope_slides
"""

import netCDF4
import numpy as np
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Polygon

from cl61_calibration import config
from cl61_calibration.calibration import monthly as mo
from cl61_calibration.calibration import profiles as pr
from cl61_calibration.multiscatter import adiabatic as ad
from cl61_calibration.multiscatter import thermo
from cl61_calibration.multiscatter.mie import gamma_distribution
from cl61_calibration.visualization.example_month import (
    BLUE,
    GREEN,
    GREY,
    INK,
    LIGHT,
    MUTED,
    NAMES,
    ORANGE,
    PURPLE,
    STYLE,
    check_band,
    clouds_at,
    plt,
    simulate,
    single_scattering,
)

BIG, SMALL = PURPLE, ORANGE  # the two example clouds (lowest and highest eta*S)
TYPES = {
    "clean_arctic": ("clean Arctic", "Pallas, Finland: typically 50–150"),
    "boreal_forest": ("boreal forest", "Puijo, Finland: mean 217, measured in cloud"),
    "european_continental": ("European continental", "Cabauw, Netherlands: about 400"),
    "maritime": ("maritime", "estimate, not yet confirmed"),
    "alpine": ("alpine", "estimate, not yet confirmed"),
    "antarctic": ("Antarctic", "estimate, not yet confirmed"),
}


def bounds(m, alg, site_type):
    """(variants, heights, gamma_ad, lower, upper[variant, height, gamma_ad])."""
    with netCDF4.Dataset(ad.bounds_path(site_type, m, alg)) as nc:
        return (
            [str(x) for x in nc["variant"][:]],
            *(
                np.asarray(nc[k][:])
                for k in ("height", "gamma_ad", "eta_s_lower", "eta_s_upper")
            ),
        )


def at(tab, gammas, g):
    """Bounds table [..., gamma_ad] at the adiabatic rate g (linear)."""
    return np.apply_along_axis(lambda v: np.interp(g, gammas, v), -1, tab)


def cloud(m, n, lapse, gate, tau_max=None):
    """(height above base, extinction, r_eff um, S) of a model cloud."""
    a = m["adiabatic"]
    t = ad.cached_mie_table(m)
    lay = ad.cloud_layers(n, lapse, gate, tau_max or a["optical_depth_max"], t, a["mu"])
    return (np.arange(len(lay[0])) + 0.5) * gate, lay[0], lay[1] * 1e6, lay[2]


def load() -> dict:
    x = config.load("figures")["envelope_slides"]
    m = config.load("multiscatter")
    cfg = config.load("calibration")
    alg = cfg["fit"]["adiabatic"]["algorithm"]
    a = m["adiabatic"]
    t_k, p_pa = x["temperature_c"] + 273.15, x["pressure_hpa"] * 100
    g_ad = float(thermo.lwc_lapse_adiabatic(t_k, p_pa))
    e = clouds_at(m, alg, x["site_type"], x["height_m"], g_ad)
    var, hs, gs, lo, up = bounds(m, alg, x["site_type"])
    i = int(np.argmin(np.abs(hs - e["height"])))
    check_band(e, at(lo[0, i], gs, g_ad), at(up[0, i], gs, g_ad))
    big, small = simulate(e, e["low"]), simulate(e, e["high"])
    for q, c in ((big, e["low"]), (small, e["high"])):
        if abs(q["eta_s"] / c[0] - 1) > 0.01:
            raise RuntimeError("the simulated cloud differs from the look-up table")
    rates = {}
    for month in x["months"]:
        p = pd.Period(month, "M")
        good = mo.prepare(pr.read_month(pr.month_path(x["site"], p)), cfg)
        rates[month] = mo.select(mo.candidates(good, cfg), p, x["site"], cfg)[0]
    return dict(
        x=x,
        m=m,
        a=a,
        alg=alg,
        table=ad.cached_mie_table(m),
        t_k=t_k,
        p_pa=p_pa,
        g_ad=g_ad,
        e=e,
        big=big,
        small=small,
        rates=rates,
        var=var,
        hs=hs,
        gs=gs,
        lo=lo,
        up=up,
        i=i,
    )


# --- page elements ---


def typeset(fig):
    """Sub- and superscripts that are written as plain text in the slides."""
    for obj in fig.findobj(plt.Text):
        txt = obj.get_text()
        for plain, (sign, small) in {
            "^⅓": ("^", "1/3"),
            "^⅔": ("^", "2/3"),
            "^μ": ("^", "μ"),
            "r_eff": ("r_", "eff"),
            "r_v": ("r_", "v"),
            "Γad": ("Γ_", "ad"),
            "ρw": ("ρ_", "w"),
        }.items():
            txt = txt.replace(
                plain, f"{sign[:-1]}$\\mathregular{{{sign[-1]}{{{small}}}}}$"
            )
        obj.set_text(txt.replace("∝", "$\\propto$"))


def slide(d, n, title, sub=None):
    fig = plt.figure(figsize=(13.333, 7.5))
    fig.text(0.05, 0.925, title, fontsize=27, weight="bold", color=INK, va="center")
    if sub:
        fig.text(0.05, 0.862, sub, fontsize=16, color=MUTED, va="center")
    v = d["a"]["envelope_version"]
    fig.text(0.05, 0.028, f"ηS envelope v{v}, CL61", fontsize=11, color=MUTED)
    fig.text(0.95, 0.028, str(n), fontsize=11, color=MUTED, ha="right")
    return fig


def blocks(fig, x, y, items, size=16):
    """Headings with text below each other: (heading, text[, colour]); an empty heading
    gives text only."""
    for head, text, *col in items:
        if head:
            fig.text(x, y, head, fontsize=19, weight="bold", va="top", color=INK)
            y -= 0.053
        fig.text(
            x,
            y,
            text,
            fontsize=size,
            va="top",
            linespacing=1.5,
            color=col[0] if col else INK,
        )
        y -= 0.0405 * (size / 16) * (text.count("\n") + 1) + 0.035


def small_axes(ax, xlabel, ylabel=None):
    ax.tick_params(labelsize=13)
    ax.set_xlabel(xlabel, fontsize=14)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=14)


def two_clouds(fig, x=0.05, y=0.862):
    fig.text(
        x,
        y,
        "cloud with large droplets",
        fontsize=16,
        weight="bold",
        color=BIG,
        va="center",
    )
    fig.text(
        x + 0.22,
        y,
        "cloud with small droplets",
        fontsize=16,
        weight="bold",
        color=SMALL,
        va="center",
    )


# --- slides ---


def s_overview(d, n):
    a = d["a"]
    fig = slide(
        d,
        n,
        "How the ηS envelope is made",
        "The theory behind the liquid-cloud calibration of the Vaisala CL61",
    )
    fig.text(
        0.05,
        0.70,
        "The envelope is the range of ηS that real liquid clouds can have.\n"
        "We simulate many clouds and keep the lowest and the highest ηS.",
        fontsize=23,
        color=BLUE,
        weight="bold",
        va="center",
        linespacing=1.5,
    )
    r = a["r_eff_100_um"]
    steps = [
        (
            "1  Build a cloud",
            "Choose a droplet number and\nhow fast the liquid water\ngrows with height",
        ),
        (
            "2  Keep it realistic",
            f"No more water than rising air\ncan give; droplets of {r[0]:g}–{r[1]:g} µm\n100 m above the base",
        ),
        (
            "3  Add the optics",
            "Mie theory: how each droplet\nsize removes light and sends\nit back",
        ),
        (
            "4  Send in the laser",
            "Multiscatter gives the signal\nthat the CL61 would see",
        ),
        ("5  Calculate ηS", "Add up the signal: one number\nper cloud"),
        (
            "6  Repeat",
            f"{d['e']['runs']:,} simulations at {d['e']['n_heights']} heights;\nkeep the extremes at each\nheight",
        ),
    ]
    for k, (h, t) in enumerate(steps):
        x, y = 0.05 + (k % 3) * 0.31, 0.56 - (k // 3) * 0.25
        fig.add_artist(
            plt.Line2D([x, x + 0.28], [y, y], color=BLUE, lw=3, solid_capstyle="butt")
        )
        fig.text(x, y - 0.045, h, fontsize=20, weight="bold", va="center")
        fig.text(x, y - 0.08, t, fontsize=16, va="top", linespacing=1.45)
    return fig


def s_why(d, n):
    fig = slide(d, n, "A thick cloud gives a fixed total signal")
    ax = fig.add_axes([0.08, 0.13, 0.40, 0.66])
    for q, col in ((d["big"], BIG), (d["small"], SMALL)):
        tau = np.cumsum(q["ext"] * q["gate"])
        ax.plot(
            np.r_[0, tau], np.r_[0, np.cumsum(q["beta"]) * q["gate"]], color=col, lw=2.6
        )
        ax.axhline(q["beta"].sum() * q["gate"], color=col, lw=1.2, ls=(0, (4, 3)))
        ax.text(
            2.6,
            q["beta"].sum() * q["gate"] + 0.0006,
            f"1 / (2ηS),  ηS = {q['eta_s']:.1f} sr",
            color=INK,
            fontsize=14,
            va="bottom",
        )
    ax.set_xlim(0, 5)
    ax.set_ylim(0, 0.043)
    ax.set_xlabel("optical depth reached by the laser")
    ax.set_ylabel("signal added up so far (sr⁻¹)")
    two_clouds(fig, 0.05, 0.855)
    blocks(
        fig,
        0.55,
        0.80,
        [
            (
                "What the curve shows",
                "Deeper in the cloud less light is left, so the sum\nstops growing. The final value no longer\ndepends on how thick the cloud is.",
            ),
            (
                "",
                "sum = Σ β Δr = (1 − exp(−2ητ)) / (2ηS)\nthick cloud:  sum = 1 / (2ηS)",
                BLUE,
            ),
            (
                "The two letters",
                "S  lidar ratio: light removed by the droplets\n    divided by light sent straight back\nη  multiple scattering: below 1, because some\n    scattered light still reaches the detector",
            ),
            (
                "",
                "The equation is exact for constant η and S. The\nsimulation needs neither: ηS = 1 / (2 × sum).",
                MUTED,
            ),
        ],
    )
    return fig


def s_cloud(d, n):
    x, a = d["x"], d["a"]
    nn, g = x["example_n_cm3"], x["example_lapse_g_m3_km"]
    fig = slide(
        d,
        n,
        "The model cloud: constant droplet number, growing water",
        "Donovan et al. (2015). Everything else follows from these two assumptions.",
    )
    z, ext, r, _ = cloud(d["m"], nn, g, 1.0)
    k = z <= 200
    cols = [
        (
            np.full(k.sum(), nn),
            "droplet number N (cm⁻³)",
            "N = constant",
            "Droplets form at the cloud base.\nAbove it, no new ones form and\nnone are lost.",
            (0, 2 * nn),
        ),
        (
            g * z[k] / 1000,
            "liquid water (g m⁻³)",
            "LWC = Γ × h",
            "Rising air cools, and water\ncondenses on the droplets. Γ is\nthe water gained per km.",
            None,
        ),
        (
            r[k],
            "effective radius (µm)",
            "r ∝ (LWC / N)^⅓",
            "More water in the same number\nof droplets: they grow, fast at\nfirst and then slowly.",
            None,
        ),
        (
            ext[k] * 1000,
            "extinction (km⁻¹)",
            "α ∝ N r²",
            "More droplet area per volume:\nthe cloud gets denser upwards,\nwith h^⅔.",
            None,
        ),
    ]
    for i, (v, lab, f, t, lim) in enumerate(cols):
        x0 = 0.085 + i * 0.232
        ax = fig.add_axes([x0, 0.39, 0.175, 0.34])
        ax.plot(v, z[k], color=BLUE, lw=2.8)
        ax.set_ylim(0, 200)
        ax.set_xlim(*(lim or (0, None)))
        small_axes(ax, lab, "height above base h (m)" if i == 0 else None)
        fig.text(
            x0 - 0.01, 0.775, f, fontsize=19, weight="bold", color=BLUE, va="center"
        )
        fig.text(x0 - 0.01, 0.275, t, fontsize=14, va="top", linespacing=1.5)
    fig.text(
        0.05,
        0.105,
        f"Example: N = {nn:g} cm⁻³, Γ = {g:g} g m⁻³ km⁻¹.  Radius: r = [3 LWC / (4π ρw N k)]^⅓, with k = {ad.k_ratio(a['mu']):.3f} for the spread of droplet sizes.",
        fontsize=13,
        color=MUTED,
        va="center",
    )
    return fig


def s_number(d, n):
    x, a = d["x"], d["a"]
    g = x["example_lapse_g_m3_km"]
    fig = slide(
        d,
        n,
        "Droplet number N: the same water in more, smaller droplets",
        f"Three clouds with the same liquid water, Γ = {g:g} g m⁻³ km⁻¹",
    )
    tones = ["#8fbcf0", BLUE, "#0b2f5c"]
    axs = [fig.add_axes([0.075 + i * 0.225, 0.36, 0.18, 0.42]) for i in range(2)]
    for nn, col in zip(x["compare_n_cm3"], tones, strict=True):
        z, ext, r, _ = cloud(d["m"], nn, g, 1.0, 40)
        k = z <= 200
        axs[0].plot(r[k], z[k], color=col, lw=2.6)
        axs[1].plot(ext[k] * 1000, z[k], color=col, lw=2.6, label=f"N = {nn:g}")
    for ax, lab in zip(
        axs, ("effective radius (µm)", "extinction (km⁻¹)"), strict=True
    ):
        ax.set_ylim(0, 200)
        ax.set_xlim(0, None)
        small_axes(ax, lab)
    axs[0].set_ylabel("height above base (m)", fontsize=14)
    axs[1].legend(
        frameon=False,
        fontsize=13,
        loc="lower right",
        handlelength=1.2,
        borderaxespad=0.1,
    )
    f = (x["compare_n_cm3"][-1] / x["compare_n_cm3"][0]) ** (1 / 3)
    fig.text(
        0.05,
        0.235,
        f"{x['compare_n_cm3'][-1] / x['compare_n_cm3'][0]:g} times more droplets: each one is {f:.1f} times smaller\nin radius, and the cloud is about {f:.1f} times denser.",
        fontsize=16,
        va="top",
        linespacing=1.5,
    )
    fig.text(
        0.55,
        0.80,
        "N depends on the aerosol, so on the site",
        fontsize=19,
        weight="bold",
        va="top",
    )
    ax = fig.add_axes([0.70, 0.36, 0.25, 0.37])
    st = list(TYPES)
    for i, s in enumerate(st):
        lo, hi = a["site_types"][s]
        y = len(st) - 1 - i
        ax.plot(
            [lo, hi], [y, y], color=BLUE if i < 3 else GREY, lw=9, solid_capstyle="butt"
        )
        ax.text(hi + 8, y, f"{lo:g}–{hi:g}", va="center", fontsize=13)
    ax.set_yticks(range(len(st)), [TYPES[s][0] for s in st][::-1])
    ax.set_xlim(0, 540)
    ax.set_ylim(-0.6, len(st) - 0.4)
    ax.grid(axis="y", visible=False)
    small_axes(ax, "droplet number N (cm⁻³)")
    blocks(
        fig,
        0.55,
        0.235,
        [
            (
                "",
                "\n".join(f"{TYPES[s][0]}:  {TYPES[s][1]}" for s in st[:3])
                + "\nGrey: estimates for the other sites, not yet confirmed.",
            )
        ],
        14,
    )
    return fig


def parcel(t_k, p_pa, depth, dz=1.0):
    """Saturated parcel lifted from (t_k, p_pa): height, T (K), vapour mixing ratio
    (g/kg) and condensed water (g m-3), in steps of dz."""
    z = np.arange(0, depth + dz / 2, dz)
    t, p, q, w = [t_k], [p_pa], [], [0.0]
    for _ in z[1:]:
        rho = p[-1] / (thermo.R_D * t[-1])
        w.append(w[-1] + float(thermo.lwc_lapse_adiabatic(t[-1], p[-1])) * dz / 1000)
        t.append(t[-1] - float(thermo.moist_lapse_rate(t[-1], p[-1])) * dz)
        p.append(p[-1] - rho * thermo.G * dz)
    t, p = np.array(t), np.array(p)
    es = thermo.e_sat_liquid(t)
    q = thermo.EPS * es / (p - es) * 1000
    return z, t, q, np.array(w)


def s_adiabatic(d, n):
    x = d["x"]
    fig = slide(
        d,
        n,
        "Adiabatic lapse rate: rising air cools and water condenses",
        f"Air rising from a cloud base at {x['temperature_c']:g} °C and {x['pressure_hpa']:g} hPa, without mixing",
    )
    z, t, q, w = parcel(d["t_k"], d["p_pa"], 300)
    lapse = float(thermo.moist_lapse_rate(d["t_k"], d["p_pa"])) * 1000
    cols = [
        (
            t - 273.15,
            "temperature (°C)",
            "1  The air cools",
            f"Pressure falls, so the air\nexpands and cools, here by\n{lapse:.1f} °C per km. The heat of\ncondensation slows this down.",
        ),
        (
            q,
            "water vapour (g per kg air)",
            "2  It holds less vapour",
            f"Cooler air holds less vapour.\nOver these {z[-1]:.0f} m the vapour\nfalls from {q[0]:.2f} to {q[-1]:.2f} g per kg.",
        ),
        (
            w,
            "liquid water (g m⁻³)",
            "3  The rest condenses",
            f"The vapour that is lost becomes\ndroplets. Here {w[100]:.2f} g m⁻³ after\n100 m: almost a straight line.",
        ),
    ]
    for i, (v, lab, h, txt) in enumerate(cols):
        x0 = 0.085 + i * 0.31
        ax = fig.add_axes([x0, 0.45, 0.235, 0.29])
        ax.plot(v, z, color=BLUE, lw=2.8)
        ax.set_ylim(0, z[-1])
        if i == 2:
            ax.set_xlim(0, None)
        small_axes(ax, lab, "height above base (m)" if i == 0 else None)
        fig.text(x0 - 0.01, 0.785, h, fontsize=19, weight="bold", va="center")
        fig.text(x0 - 0.01, 0.35, txt, fontsize=15, va="top", linespacing=1.45)
    fig.text(
        0.05,
        0.105,
        f"Γad = −ρ · dr/dz = {d['g_ad']:.2f} g m⁻³ km⁻¹",
        fontsize=20,
        weight="bold",
        color=BLUE,
        va="center",
    )
    fig.text(
        0.46,
        0.105,
        "r: vapour that saturated air holds (g per kg), ρ: air density.\nΓad is the slope of the line in 3: the most water that a cloud can gain.",
        fontsize=13,
        color=MUTED,
        va="center",
        linespacing=1.4,
    )
    return fig


def s_rate(d, n):
    x = d["x"]
    fig = slide(d, n, "Warm clouds gain more water than cold ones")
    ax = fig.add_axes([0.075, 0.38, 0.38, 0.41])
    t = np.linspace(-25, 20, 91)
    for p, col in zip(x["pressures_hpa"], ("#0b2f5c", BLUE, "#8fbcf0"), strict=True):
        y = thermo.lwc_lapse_adiabatic(t + 273.15, p * 100)
        ax.plot(t, y, color=col, lw=2.6, label=f"{p:g} hPa")
    ax.plot(x["temperature_c"], d["g_ad"], "o", ms=10, color=ORANGE)
    ax.annotate(
        "example",
        (x["temperature_c"], d["g_ad"]),
        (x["temperature_c"] + 3, d["g_ad"] - 0.35),
        fontsize=14,
        color=INK,
        arrowprops=dict(arrowstyle="-", color=MUTED),
    )
    ax.legend(frameon=False, fontsize=13, loc="upper left")
    ax.set_ylim(0, 3)
    ax.set_xlim(-25, 20)
    small_axes(ax, "temperature at the cloud (°C)", "adiabatic rate Γad (g m⁻³ km⁻¹)")
    ax = fig.add_axes([0.56, 0.38, 0.38, 0.41])
    names = [pd.Period(k, "M").strftime("%B %Y") for k in x["months"]]
    for (_, s), col, nm in zip(d["rates"].items(), (BLUE, ORANGE), names, strict=True):
        s = s.sample(min(len(s), 3000), random_state=1)
        ax.plot(
            s.gamma_ad,
            s.height / 1000,
            ".",
            ms=3,
            color=col,
            alpha=0.35,
            rasterized=True,
        )
        ax.plot([], [], "o", ms=8, color=col, label=nm)
    ax.legend(frameon=False, fontsize=13, loc="upper right")
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 5)
    small_axes(ax, "adiabatic rate Γad (g m⁻³ km⁻¹)", "cloud height (km)")
    fig.text(
        0.56,
        0.835,
        f"Measured cloud profiles, {NAMES.get(x['site'], x['site'])}",
        fontsize=16,
        weight="bold",
        va="center",
    )
    fig.text(0.075, 0.835, "Calculated", fontsize=16, weight="bold", va="center")
    lo, mid = (float(thermo.lwc_lapse_adiabatic(c + 273.15, 85000)) for c in (-20, 10))
    med = [s.gamma_ad.median() for s in d["rates"].values()]
    blocks(
        fig,
        0.05,
        0.26,
        [
            (
                "",
                f"Warm air holds more vapour, and loses more of it\nfor each degree of cooling: {mid:.1f} g m⁻³ km⁻¹ at 10 °C,\nbut only {lo:.1f} at −20 °C (850 hPa).",
            )
        ],
    )
    blocks(
        fig,
        0.535,
        0.26,
        [
            (
                "",
                f"Every profile gets its own Γad, from the temperature\nand pressure of the weather model (ECMWF) at its cloud.\nMedian: {med[0]:.2f} in {names[0].split()[0]}, {med[1]:.2f} in {names[1].split()[0]}.",
            )
        ],
    )
    return fig


def s_limits(d, n):
    a, mu = d["a"], d["a"]["mu"]
    g_ad, ref = d["g_ad"], d["a"]["r_eff_ref_height_m"]
    r0, r1 = a["r_eff_100_um"]
    ns = list(d["e"]["curves"])
    fig = slide(
        d,
        n,
        "Which clouds are allowed: three limits",
        f"Each line is one droplet number N; each point on it is one cloud ({TYPES[d['x']['site_type']][0]} site)",
    )
    ax = fig.add_axes([0.085, 0.13, 0.43, 0.67])
    r = np.geomspace(2, 14, 100)
    unit = ad.lapse_for_r_eff(1.0, 1.0, mu, ref)
    tones = plt.get_cmap("Blues")(np.linspace(0.4, 1.0, len(ns)))
    rmax = {}
    poly_r = np.geomspace(r0, min(r1, (g_ad / (unit * ns[0])) ** (1 / 3)), 60)
    top = np.minimum(g_ad, unit * ns[-1] * poly_r**3)
    ax.fill_between(
        poly_r, unit * ns[0] * poly_r**3, top, color=GREEN, alpha=0.18, lw=0
    )
    for nn, col in zip(ns, tones, strict=True):
        y = unit * nn * r**3
        ax.plot(r, y, color=GREY, lw=1)
        rmax[nn] = min(r1, (g_ad / (unit * nn)) ** (1 / 3))
        q = np.geomspace(r0, rmax[nn], 50)
        ax.plot(q, unit * nn * q**3, color=col, lw=3)
        ax.plot(rmax[nn], unit * nn * rmax[nn] ** 3, "o", color=col, ms=7)
    ax.axhline(g_ad, color=ORANGE, lw=2.2)
    ax.axvline(r0, color=MUTED, lw=1.6, ls=(0, (4, 3)))
    ax.axvline(r1, color=MUTED, lw=1.6, ls=(0, (4, 3)))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2.5, 14)
    ax.set_ylim(0.03, 8)
    ax.set_xticks([3, 4, 5, 6, 8, 10, 12], ["3", "4", "5", "6", "8", "10", "12"])
    ax.minorticks_off()
    ax.set_yticks(
        [0.05, 0.1, 0.2, 0.5, 1, 2, 5], ["0.05", "0.1", "0.2", "0.5", "1", "2", "5"]
    )
    ax.text(3.1, g_ad * 1.08, f"Γad = {g_ad:.2f}", fontsize=14, va="bottom")
    ax.text(3.95, 0.75, f"N = {ns[-1]:g}", fontsize=14, ha="right", va="bottom")
    ax.text(6.3, unit * ns[0] * 6.3**3 * 0.85, f"N = {ns[0]:g}", fontsize=14, va="top")
    ax.set_xlabel(f"droplet radius {ref:g} m above the base (µm)")
    ax.set_ylabel("water gained, Γ (g m⁻³ km⁻¹)")
    u = ns[-1] * unit * r1**3 / g_ad
    blocks(
        fig,
        0.565,
        0.80,
        [
            (
                "1  Droplet number",
                f"N = {ns[0]:g} to {ns[-1]:g} cm⁻³, from the type of site.",
            ),
            (
                "2  Droplet size",
                f"{r0:g} to {r1:g} µm, {ref:g} m above the base. The signal comes\nmostly from the lowest 100–200 m, so the size there\nmatters most (range from Donovan et al., 2015).",
            ),
            (
                "3  Water: Γ ≤ Γad",
                f"Mixing with dry air removes water, so rising air sets\nthe maximum. Without this limit, {ns[-1]:g} droplets of\n{r1:g} µm would need {u:.0f} times more water than that.",
            ),
            (
                "Result",
                "Large droplets exist only where N is small:\n"
                + ",  ".join(f"{rmax[k]:.1f} µm for N = {k:g}" for k in (ns[0], ns[-1]))
                + ".",
            ),
            ("", f"Γ = (4/3) π ρw N k r³ / {ref:g} m", BLUE),
        ],
        15.5,
    )
    return fig


def s_spread(d, n):
    x, a = d["x"], d["a"]
    re = x["compare_r_eff_um"]
    fig = slide(d, n, "Droplets in a cloud are not all the same size")
    ax = fig.add_axes([0.08, 0.13, 0.42, 0.68])
    styles = {4: (GREY, (0, (4, 2))), a["mu"]: (BLUE, "-"), 16: (INK, (0, (1.5, 1.5)))}
    for mu in x["compare_mu"]:
        r, _ = gamma_distribution(re * 1e-6, mu, d["m"]["instrument"]["wavelength_m"])
        r = r * 1e6
        w = r**mu * np.exp(-(mu + 3) * r / re)
        w /= np.trapezoid(w, r)
        col, ls = styles[mu]
        ax.plot(
            r,
            w,
            color=col,
            ls=ls,
            lw=3.2 if mu == a["mu"] else 2,
            label=f"μ = {mu:g}" + (" (used)" if mu == a["mu"] else ""),
        )
    ax.axvline(re, color=ORANGE, lw=1.6)
    ax.text(
        re + 0.25,
        ax.get_ylim()[1] * 0.97,
        f"effective radius\n{re:g} µm",
        fontsize=14,
        va="top",
    )
    ax.legend(frameon=False, loc="center right")
    ax.set_xlim(0, 20)
    ax.set_ylim(0, None)
    ax.set_xlabel("droplet radius r (µm)")
    ax.set_ylabel("share of the droplets per µm")
    mu = a["mu"]
    blocks(
        fig,
        0.56,
        0.80,
        [
            (
                "Gamma distribution",
                "The droplets at each height are spread around a\nmean size. The shape μ sets how wide the spread is.",
            ),
            ("", "n(r) ∝ r^μ · exp(−(μ + 3) r / r_eff)", BLUE),
            (
                f"We use μ = {mu:g}",
                f"The spread (standard deviation / mean) is {100 / np.sqrt(mu + 1):.0f} %.\nIt lies in the range of Donovan et al. (2015).",
            ),
            (
                "Why it matters",
                f"Link between water and size:  k = r_v³ / r_eff³ = {ad.k_ratio(mu):.3f}\n(r_v: radius of the droplet with the mean volume).\nThe optics on the next slide are averages over\nthis distribution.",
            ),
            ("", "μ = 4 and μ = 16 are used to test the uncertainty.", MUTED),
        ],
    )
    return fig


def s_mie(d, n):
    t = d["table"]
    r = t.r_eff_m * 1e6
    inst = d["m"]["instrument"]
    fig = slide(
        d,
        n,
        "Mie theory: what one droplet size does to the light",
        f"Water droplets at {inst['wavelength_m'] * 1e9:.2f} nm, averaged over the size distribution",
    )
    items = [
        (t.lidar_ratio_sr, "lidar ratio S (sr)", (0, 150)),
        (t.ext_per_droplet_m2 * 1e12, "light removed per droplet (µm²)", None),
    ]
    for i, (v, lab, lim) in enumerate(items):
        ax = fig.add_axes([0.08 + i * 0.47, 0.37, 0.39, 0.43])
        ax.plot(r, v, color=INK, lw=2.4)
        ax.set_xscale("log")
        ax.set_xlim(0.3, 20)
        ax.set_xticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])
        ax.minorticks_off()
        if lim:
            ax.set_ylim(*lim)
        else:
            ax.set_yscale("log")
            ax.minorticks_off()
            ax.set_ylim(0.1, 3000)
            ax.plot(r, 2 * np.pi * r**2, color=MUTED, lw=1.6, ls=(0, (4, 3)))
            ax.text(
                4.2, 8, "dashed: twice the\ndroplet's area", fontsize=13, color=MUTED
            )
        for c, col in ((d["e"]["low"], BIG), (d["e"]["high"], SMALL)):
            ax.plot(c[3], np.interp(c[3], r, v), "o", ms=10, color=col)
        small_axes(ax, "effective radius (µm)", lab)
    k = (r >= d["a"]["r_eff_100_um"][0]) & (r <= d["a"]["r_eff_100_um"][1])
    j = int(np.argmax(t.lidar_ratio_sr))
    s = t.lidar_ratio_sr
    blocks(
        fig,
        0.05,
        0.255,
        [
            (
                "",
                f"S is {s[k].min():.0f}–{s[k].max():.0f} sr for 3–12 µm: this is why liquid clouds\nsuit calibration. Near {r[j]:.1f} µm it rises to {s[j]:.0f} sr, but such\nsmall droplets occur only close to the cloud base.",
            )
        ],
    )
    blocks(
        fig,
        0.53,
        0.255,
        [
            (
                "",
                "Extinction = N × light removed per droplet. A large droplet\nremoves about twice the light that hits it: half by reflection\nand refraction, half by diffraction at its edge.",
            )
        ],
    )
    fig.text(
        0.05,
        0.085,
        "dots: the two example clouds, 100 m above the base",
        fontsize=13,
        color=MUTED,
        va="center",
    )
    return fig


def s_layers(d, n):
    e = d["e"]
    fig = slide(
        d, n, "The cloud is built layer by layer, until almost no light is left"
    )
    two_clouds(fig)
    cols = [
        ("r_eff", "effective radius (µm)", 1),
        ("s", "lidar ratio S (sr)", 1),
        ("ext", "extinction (km⁻¹)", 1000),
        ("left", "light left (%)", 1),
    ]
    top = 300
    for i, (key, lab, f) in enumerate(cols):
        ax = fig.add_axes([0.085 + i * 0.232, 0.40, 0.175, 0.38])
        for q, col in ((d["big"], BIG), (d["small"], SMALL)):
            v = (
                100 * np.exp(-np.cumsum(q["ext"] * q["gate"]))
                if key == "left"
                else q[key] * f
            )
            ax.plot(v, q["z"], color=col, lw=2.6)
        ax.set_ylim(0, top)
        ax.set_xlim(0, None)
        small_axes(ax, lab, "height above base (m)" if i == 0 else None)
    g = d["m"]["grid"]["gate_m"]
    c = [
        f"N = {q[1]:g} cm⁻³,  Γ = {q[2]:.2f} g m⁻³ km⁻¹,  {q[3]:.1f} µm at 100 m"
        for q in (e["low"], e["high"])
    ]
    fig.text(0.05, 0.295, c[0], fontsize=15, color=BIG, weight="bold", va="center")
    fig.text(0.52, 0.295, c[1], fontsize=15, color=SMALL, weight="bold", va="center")
    z1 = [
        q["z"][np.searchsorted(np.cumsum(q["ext"] * q["gate"]), 1)]
        for q in (d["big"], d["small"])
    ]
    blocks(
        fig,
        0.05,
        0.245,
        [
            (
                "",
                f"Layers are {g:g} m thick, like the gates of the CL61, and thinner if the cloud is dense (at least {d['a']['min_cloud_gates'][d['alg']]} layers).\n"
                f"The cloud ends at optical depth {d['a']['optical_depth_max']:g}, where {100 * np.exp(-d['a']['optical_depth_max']):.1f} % of the light is left. A deeper cloud changes ηS by less than 0.1 %.\n"
                f"The laser reaches optical depth 1 after about {z1[0]:.0f} m in the cloud with large droplets, and {z1[1]:.0f} m in the other.",
            )
        ],
        15,
    )
    return fig


def s_multiple(d, n):
    inst = d["m"]["instrument"]
    h = d["e"]["height"]
    fig = slide(d, n, "Multiple scattering: some scattered light is not lost")
    ax = fig.add_axes([0.05, 0.10, 0.41, 0.74])
    ax.set_axis_off()
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(0, 10)
    ax.add_patch(
        Polygon([(-1.2, 6.2), (1.2, 6.2), (1.2, 9.8), (-1.2, 9.8)], color=LIGHT, lw=0)
    )
    ax.add_patch(
        Polygon([(0, 0.4), (-0.95, 9.8), (0.95, 9.8)], color=BLUE, alpha=0.13, lw=0)
    )
    ax.add_patch(
        Polygon([(0, 0.4), (-0.45, 9.8), (0.45, 9.8)], color=BLUE, alpha=0.30, lw=0)
    )
    ax.plot([-0.1, 0.1], [0.35, 0.35], color=INK, lw=8, solid_capstyle="butt")
    ax.text(0.16, 0.35, "CL61", fontsize=15, va="center")

    def path(pts, col):
        for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:], strict=True):
            ax.annotate(
                "",
                (xb, yb),
                (xa, ya),
                arrowprops=dict(
                    arrowstyle="-|>", color=col, lw=2, shrinkA=0, shrinkB=0
                ),
            )
        for q in pts[1:-1]:
            ax.plot(*q, "o", ms=7, color=INK, zorder=4)

    path([(0, 0.6), (-0.12, 7.0), (-0.04, 0.6)], INK)
    path([(0.02, 0.6), (0.14, 7.0), (0.38, 8.9), (0.06, 0.6)], GREEN)
    path([(0.0, 0.6), (-0.3, 7.6), (-1.15, 9.2)], ORANGE)
    ax.text(-1.18, 6.35, "cloud", fontsize=14, color=MUTED)
    ax.text(0.40, 3.4, "view", fontsize=15, color=BLUE)
    ax.text(-0.22, 4.2, "laser\nbeam", fontsize=15, color=BLUE, ha="right", va="center")
    ax.plot([-0.2, -0.1], [4.2, 4.2], color=BLUE, lw=1)
    half = [inst["divergence_rad"], inst["fov_half_width_rad"]]
    lam = inst["wavelength_m"]
    ang = [lam / (np.pi * c[3] * 1e-6) for c in (d["e"]["low"], d["e"]["high"])]
    out = [half[1] * h / np.tan(q) for q in ang]
    fig.text(
        0.05,
        0.085,
        "Not to scale. Black: scattered once. Green: scattered twice, still in view. Orange: lost.",
        fontsize=13,
        color=MUTED,
        va="center",
    )
    blocks(
        fig,
        0.50,
        0.82,
        [
            (
                "Forward scattering",
                "About half of the scattered light is diffracted and stays\nclose to the beam. If it is still in view, it can be scattered\nback and counted. The cloud then looks less opaque: η < 1.",
            ),
            (
                f"Very narrow view: radius {half[1] * h:.2f} m at {h / 1000:.1f} km",
                f"The laser beam has a radius of {half[0] * h:.2f} m there\n({half[0] * 1e3:g} mrad; the view is {half[1] * 1e3:g} mrad).",
            ),
            (
                "Large droplets keep more light in view",
                f"Diffraction angle ≈ wavelength / (π × radius):\n{np.degrees(ang[0]):.1f}° for {d['e']['low'][3]:.0f} µm: light leaves the view after about {out[0]:.0f} m\n{np.degrees(ang[1]):.1f}° for {d['e']['high'][3]:.0f} µm: light leaves the view after about {out[1]:.0f} m",
            ),
            (
                "Multiscatter 1.2.11 calculates this",
                "Up to 5 scatterings at small angles one by one\n(“explicit” algorithm), plus light scattered at wide angles.",
            ),
        ],
        15,
    )
    return fig


def s_signal(d, n):
    fig = slide(
        d,
        n,
        "The simulated signal gives ηS",
        f"Cloud base at {d['e']['height'] / 1000:.1f} km. Shaded: the signal added by multiple scattering.",
    )
    items = (("large droplets", d["big"], BIG), ("small droplets", d["small"], SMALL))
    xm = max(q["beta"].max() for q in (d["big"], d["small"])) * 1e4 * 1.08
    for i, (name, q, col) in enumerate(items):
        ax = fig.add_axes([0.08 + i * 0.30, 0.13, 0.25, 0.62])
        s, b = q["single"] * 1e4, q["beta"] * 1e4
        ax.fill_betweenx(q["z"], s, b, color=col, alpha=0.25, lw=0)
        ax.plot(s, q["z"], color=MUTED, lw=2, ls=(0, (4, 2)), label="scattered once")
        ax.plot(b, q["z"], color=col, lw=2.8, label="all light")
        ax.set_xlim(0, xm)
        ax.set_ylim(0, 450)
        ax.legend(frameon=False, fontsize=14, loc="upper right")
        small_axes(
            ax,
            "backscatter (10⁻⁴ m⁻¹ sr⁻¹)",
            "height above base (m)" if i == 0 else None,
        )
        fig.text(
            0.08 + i * 0.30,
            0.79,
            name,
            fontsize=18,
            weight="bold",
            color=col,
            va="center",
        )
    fig.text(
        0.68,
        0.79,
        "ηS = 1 / (2 × area under the curve)",
        fontsize=17,
        weight="bold",
        color=BLUE,
        va="center",
    )
    rows = [
        ("", "large", "small"),
        ("scattered once", *(f"{q['eta_s_single']:.1f} sr" for _, q, _ in items)),
        ("all light: ηS", *(f"{q['eta_s']:.1f} sr" for _, q, _ in items)),
        ("ratio: η", *(f"{q['eta_s'] / q['eta_s_single']:.2f}" for _, q, _ in items)),
    ]
    for j, row in enumerate(rows):
        y = 0.70 - j * 0.065
        for xx, txt, col in zip(
            (0.68, 0.845, 0.93), row, (INK, BIG, SMALL), strict=True
        ):
            fig.text(
                xx,
                y,
                txt,
                fontsize=17,
                va="center",
                color=col if j in (0,) else INK,
                weight="bold" if j in (0, 2) else "normal",
                ha="left" if xx < 0.7 else "center",
            )
        if j == 0:
            fig.add_artist(plt.Line2D([0.68, 0.96], [y - 0.032] * 2, color=GREY, lw=1))
    blocks(
        fig,
        0.68,
        0.43,
        [
            (
                "",
                "Without multiple scattering both clouds\nwould be almost equal. With it, the cloud\nwith large droplets sends back more\nsignal and has a lower ηS.",
            ),
            (
                "",
                "The measured ηS is calculated in the\nsame way: add up the cloud signal.",
                MUTED,
            ),
        ],
        15.5,
    )
    return fig


def s_causes(d, n):
    e, a = d["e"], d["a"]
    fig = slide(
        d,
        n,
        "Why ηS differs between clouds: mostly multiple scattering",
        f"All allowed clouds at {e['height'] / 1000:.1f} km, one line per droplet number N",
    )
    ns = list(e["curves"])
    tones = plt.get_cmap("Blues")(np.linspace(0.4, 1.0, len(ns)))
    unit = ad.lapse_for_r_eff(1.0, 1.0, a["mu"], a["r_eff_ref_height_m"])
    axs = [fig.add_axes([0.08 + i * 0.47, 0.35, 0.39, 0.43]) for i in range(2)]
    etas, ss = [], []
    for (nn, (r, y)), col in zip(e["curves"].items(), tones, strict=True):
        s1 = []
        for q in r:
            lapse = unit * nn * q**3
            gate = d["m"]["grid"]["gate_m"] / ad.refinement(
                nn, lapse, d["table"], d["m"], d["alg"]
            )
            lay = ad.cloud_layers(
                nn, lapse, gate, a["optical_depth_max"], d["table"], a["mu"]
            )
            s1.append(1 / (2 * single_scattering(lay, gate).sum() * gate))
        s1 = np.array(s1)
        axs[0].plot(r, s1, color=col, lw=2.4, label=f"N = {nn:g}")
        axs[1].plot(r, y / s1, color=col, lw=2.4)
        etas += list(y / s1)
        ss += list(s1)
    axs[0].set_ylim(12, 22)
    axs[1].set_ylim(0.6, 1.0)
    axs[0].legend(frameon=False, fontsize=12.5, ncol=3, loc="lower left")
    for ax, lab in zip(
        axs,
        ("S averaged over the cloud (sr)", "multiple scattering factor η"),
        strict=True,
    ):
        small_axes(ax, "droplet radius 100 m above the base (µm)", lab)
    blocks(
        fig,
        0.05,
        0.245,
        [
            (
                "",
                f"S changes little: {min(ss):.1f} to {max(ss):.1f} sr. It is somewhat higher when\nthere are many tiny droplets near the cloud base.",
            )
        ],
    )
    blocks(
        fig,
        0.53,
        0.245,
        [
            (
                "",
                f"η falls from {max(etas):.2f} to {min(etas):.2f}. Larger droplets scatter closer to\nthe beam. With more droplets the path between two\nscatterings is shorter. Both keep more light in view.",
            )
        ],
    )
    return fig


def s_extremes(d, n):
    e, a = d["e"], d["a"]
    lo, hi = e["low"], e["high"]
    fig = slide(
        d,
        n,
        "One height: keep the lowest and the highest ηS",
        f"Cloud base at {e['height'] / 1000:.1f} km, Γad = {d['g_ad']:.2f} g m⁻³ km⁻¹, {TYPES[d['x']['site_type']][0]} site",
    )
    ax = fig.add_axes([0.08, 0.13, 0.48, 0.68])
    tones = plt.get_cmap("Blues")(np.linspace(0.4, 1.0, len(e["curves"])))
    ax.axhspan(lo[0], hi[0], color=GREEN, alpha=0.13, lw=0)
    for v in (lo[0], hi[0]):
        ax.axhline(v, color=GREEN, lw=2.2)
    for (nn, (r, y)), col in zip(e["curves"].items(), tones, strict=True):
        ax.plot(r, y, color=col, lw=2.4, label=f"N = {nn:g}")
        ax.plot(r[-1], y[-1], "|", ms=12, mew=2.4, color=col)
    ax.plot(hi[3], hi[0], "o", ms=12, color=SMALL, zorder=5)
    ax.plot(lo[3], lo[0], "o", ms=12, color=BIG, zorder=5)
    ax.text(
        hi[3] + 0.2, hi[0] + 0.08, f"highest: {hi[0]:.1f} sr", fontsize=15, va="bottom"
    )
    ax.text(
        lo[3] - 0.2,
        lo[0] - 0.1,
        f"lowest: {lo[0]:.1f} sr",
        fontsize=15,
        va="top",
        ha="right",
    )
    ax.legend(
        frameon=False,
        fontsize=13,
        ncol=1,
        loc="upper right",
        bbox_to_anchor=(1.0, 0.93),
    )
    ax.set_ylim(lo[0] - 0.7, hi[0] + 0.7)
    ax.set_xlabel("droplet radius 100 m above the base (µm)")
    ax.set_ylabel("ηS (sr)")
    blocks(
        fig,
        0.61,
        0.80,
        [
            (
                "Upper edge",
                f"The smallest droplets allowed ({hi[3]:.0f} µm)\nand few of them (N = {hi[1]:g}): most of the\nscattered light leaves the view.",
            ),
            (
                "Lower edge",
                f"The largest droplets allowed. Each line ends\nwhere the water reaches Γad. For N = {lo[1]:g} that\nis {lo[3]:.1f} µm, so {a['r_eff_100_um'][1]:g} µm is never reached here.",
            ),
            (
                "Why a range and not one value",
                "The lidar does not tell us N or the droplet size\nof a cloud. Any value inside the band is\npossible for a correctly calibrated CL61.",
            ),
            (
                "",
                "At this height both edges come from\nthe lowest N.",
                MUTED,
            ),
        ],
        15.5,
    )
    return fig


def s_heights(d, n):
    x, e = d["x"], d["e"]
    fig = slide(d, n, "Repeat for every height and every adiabatic rate")
    ax = fig.add_axes([0.08, 0.36, 0.38, 0.44])
    g = d["g_ad"]
    k = d["hs"] <= 5100
    lo, up = at(d["lo"][0], d["gs"], g), at(d["up"][0], d["gs"], g)
    z = d["hs"][k] / 1000
    ax.fill_betweenx(z, lo[k], up[k], color=GREEN, alpha=0.22, lw=0)
    ax.plot(lo[k], z, color=GREEN, lw=2.4)
    ax.plot(up[k], z, color=GREEN, lw=2.4)
    for q, ls in zip(
        x["gamma_ad_g_m3_km"],
        ((0, (1.5, 1.5)), (0, (4, 2)), (0, (7, 2, 1.5, 2))),
        strict=True,
    ):
        ax.plot(
            at(d["lo"][0], d["gs"], q)[k],
            z,
            color=INK,
            lw=1.5,
            ls=ls,
            label=f"lower edge, Γad = {q:g}",
        )
    ax.legend(
        frameon=False, fontsize=12, loc="upper right", bbox_to_anchor=(1.03, 1.02)
    )
    ax.set_ylim(0, 5)
    ax.set_xlim(10, 24)
    small_axes(ax, "ηS (sr)", "cloud height (km)")
    fig.text(
        0.08,
        0.84,
        f"Against height, green: Γad = {g:.2f}",
        fontsize=16,
        weight="bold",
        va="center",
    )
    ax = fig.add_axes([0.56, 0.36, 0.38, 0.44])
    ax.fill_between(
        d["gs"], d["lo"][0, d["i"]], d["up"][0, d["i"]], color=GREEN, alpha=0.22, lw=0
    )
    for t in (d["lo"], d["up"]):
        ax.plot(d["gs"], t[0, d["i"]], color=GREEN, lw=2.4)
    for c, col in ((e["low"], BIG), (e["high"], SMALL)):
        ax.plot(g, c[0], "o", ms=10, color=col, zorder=5)
    ax.set_xlim(0, 3)
    ax.set_ylim(10, 20)
    small_axes(ax, "adiabatic rate Γad (g m⁻³ km⁻¹)", "ηS (sr)")
    fig.text(
        0.56,
        0.84,
        f"Against Γad, at {e['height'] / 1000:.1f} km",
        fontsize=16,
        weight="bold",
        va="center",
    )
    j = [int(np.argmin(np.abs(d["hs"] - q))) for q in (500, 5000)]
    a = d["a"]
    r1 = a["r_eff_100_um"][1]
    n0 = a["site_types"][x["site_type"]][0]
    g1 = ad.lapse_for_r_eff(n0, r1, a["mu"], a["r_eff_ref_height_m"])
    blocks(
        fig,
        0.05,
        0.25,
        [
            (
                "",
                f"Higher up the view is wider, so more scattered light\nstays inside and ηS falls: the lower edge goes from\n{lo[j[0]]:.1f} sr at 0.5 km to {lo[j[1]]:.1f} sr at 5 km.",
            )
        ],
    )
    blocks(
        fig,
        0.535,
        0.25,
        [
            (
                "",
                f"More water allows larger droplets, which lowers the\nlower edge, up to the {r1:g} µm limit (Γad = {g1:.1f}). The upper\nedge is set by the smallest droplets, not by Γad.",
            )
        ],
    )
    fig.text(
        0.05,
        0.085,
        "The calibration reads both edges for each measured profile, at its own height and Γad.",
        fontsize=15,
        color=BLUE,
        weight="bold",
        va="center",
    )
    return fig


def s_types(d, n):
    e, g = d["e"], d["g_ad"]
    fig = slide(
        d,
        n,
        "The type of site changes the band only a little",
        f"Same height ({e['height'] / 1000:.1f} km) and same Γad ({g:.2f} g m⁻³ km⁻¹) for all; only the range of N differs",
    )
    ax = fig.add_axes([0.24, 0.15, 0.33, 0.63])
    st = list(TYPES)
    v = {}
    for i, s in enumerate(st):
        _, hs, gs, lo, up = bounds(d["m"], d["alg"], s)
        k = int(np.argmin(np.abs(hs - e["height"])))
        v[s] = (float(at(lo[0, k], gs, g)), float(at(up[0, k], gs, g)))
        y = len(st) - 1 - i
        ax.plot(v[s], [y, y], color=GREEN, lw=12, alpha=0.45, solid_capstyle="butt")
        ax.text(
            v[s][0] - 0.08, y, f"{v[s][0]:.1f}", ha="right", va="center", fontsize=14
        )
        ax.text(
            v[s][1] + 0.08, y, f"{v[s][1]:.1f}", ha="left", va="center", fontsize=14
        )
    ax.set_yticks(
        range(len(st)),
        [
            f"{TYPES[s][0]}\nN = {d['a']['site_types'][s][0]:g}–{d['a']['site_types'][s][1]:g}"
            for s in st
        ][::-1],
    )
    ax.set_xlim(12, 19)
    ax.set_ylim(-0.6, len(st) - 0.4)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("ηS (sr)")
    b, c = v["boreal_forest"], v["european_continental"]
    blocks(
        fig,
        0.62,
        0.80,
        [
            (
                "The lowest N decides",
                "With few droplets, large ones are possible\n(lower edge), and small ones keep the least\nlight in view (upper edge). All types that start\nat N = 50 have nearly the same band.",
            ),
            (
                "European continental differs",
                f"N starts at 100, so the droplets stay smaller:\nthe lower edge is {100 * (c[0] / b[0] - 1):.0f} % higher than for boreal\nforest. The upper edge comes from many tiny\ndroplets near the base.",
            ),
            (
                "In practice",
                "Γad differs more between sites: cold clouds\ngain less water, so their droplets stay smaller.",
            ),
        ],
        15.5,
    )
    return fig


def s_uncertain(d, n):
    a = d["a"]
    sy = a["systematic"]
    nf = sy["n_floor"][d["x"]["site_type"]]
    n0 = a["site_types"][d["x"]["site_type"]][0]
    r0, r1 = a["r_eff_100_um"]
    groups = [
        (
            f"lowest N: {nf[0]:g} or {nf[1]:g}\n(instead of {n0:g})",
            [f"n_floor_{q:g}" for q in nf],
        ),
        (
            f"smallest droplets: {sy['r_eff_100_min_um'][0]:g} or {sy['r_eff_100_min_um'][1]:g} µm\n(instead of {r0:g})",
            [f"r_eff_100_min_{q:g}" for q in sy["r_eff_100_min_um"]],
        ),
        (
            f"largest droplets: {sy['r_eff_100_max_um'][0]:g} or {sy['r_eff_100_max_um'][1]:g} µm\n(instead of {r1:g})",
            [f"r_eff_100_max_{q:g}" for q in sy["r_eff_100_max_um"]],
        ),
        (f"spread of sizes: μ = 4 or 16\n(instead of {a['mu']:g})", ["mu_4", "mu_16"]),
        ("width of the view:\n−10 % or +10 %", ["fov_minus_10pct", "fov_plus_10pct"]),
    ]
    assert sorted(v for _, vs in groups for v in vs) == sorted(d["var"][1:])
    fig = slide(
        d,
        n,
        "How much do our choices matter?",
        f"Change of each edge when one setting is changed ({d['e']['height'] / 1000:.1f} km, Γad = {d['g_ad']:.2f}, {TYPES[d['x']['site_type']][0]})",
    )
    j = d["i"]
    big = []
    for c, (tab, name) in enumerate(((d["lo"], "lower edge"), (d["up"], "upper edge"))):
        ax = fig.add_axes([0.25 + c * 0.195, 0.15, 0.17, 0.62])
        base = at(tab[0, j], d["gs"], d["g_ad"])
        ax.axvline(0, color=MUTED, lw=1.4)
        for i, (_, vs) in enumerate(groups):
            y = len(groups) - 1 - i
            for v, mk, dy in zip(vs, ("o", "s"), (0.13, -0.13), strict=True):
                pc = 100 * (
                    at(tab[d["var"].index(v), j], d["gs"], d["g_ad"]) / base - 1
                )
                big.append(abs(pc))
                ax.plot([0, pc], [y + dy] * 2, color=GREEN, lw=2)
                ax.plot(
                    pc,
                    y + dy,
                    mk,
                    ms=9,
                    color=GREEN,
                    mfc=GREEN if mk == "o" else "white",
                    mew=2,
                )
        ax.set_ylim(-0.6, len(groups) - 0.4)
        ax.set_xlim(-10, 10)
        ax.set_xticks([-5, 0, 5])
        ax.set_yticks(
            range(len(groups)), [g[0] for g in groups][::-1] if c == 0 else []
        )
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="y", visible=False)
        small_axes(ax, "change (%)")
        ax.set_title(name, fontsize=17, weight="bold")
    fig.text(
        0.05,
        0.072,
        "filled: first value, open: second value",
        fontsize=13,
        color=MUTED,
        va="center",
    )
    fast = clouds_at(d["m"], "fast", d["x"]["site_type"], d["e"]["height"], d["g_ad"])
    rel = [100 * (fast[k][0] / d["e"][k][0] - 1) for k in ("low", "high")]
    blocks(
        fig,
        0.66,
        0.80,
        [
            (
                "Each edge moves by a few percent",
                f"At most {max(big):.0f} % for these settings. The lowest\nN matters most for the lower edge.",
            ),
            (
                "Uncertainty of c",
                "c is fitted again with each changed envelope.\nThe range of the results is the systematic\nband of c.",
            ),
            (
                "The algorithm matters as well",
                f"The fast algorithm of Multiscatter raises the\nlower edge by {rel[0]:.0f} % and the upper by {rel[1]:.0f} %.\nWe use the explicit one: it follows each\nscattering, as the reference in Hogan (2008).",
            ),
        ],
        15.5,
    )
    return fig


def s_caveats(d, n):
    m, a = d["m"], d["a"]
    inst, e = m["instrument"], d["e"]
    fig = slide(d, n, "Assumptions and settings")
    g = d["gs"]
    for tab, q in ((d["lo"], d["big"]), (d["up"], d["small"])):
        edge = at(tab[0], g, d["g_ad"])
        shift = q["z"][np.argmax(q["beta"])]  # signal peak above the base
        moved = np.interp(d["hs"] + shift, d["hs"], edge)
        if np.max(np.abs(moved / edge - 1)[d["hs"] <= 5000]) > 0.01:
            raise RuntimeError("base or signal peak: more than 1 %")
    fig.text(0.05, 0.85, "Keep in mind", fontsize=19, weight="bold", va="top")
    notes = [
        "Only liquid water: no ice, drizzle or rain in the cloud.",
        "N is constant with height and the water grows in a straight\nline. Cloud tops, where dry air mixes in, are not modelled.",
        "Droplets start at zero size at the base. Real ones start at about\n1 µm. This matters only when N is high.",
        f"The lowest N for boreal sites ({a['site_types']['boreal_forest'][0]:g}) was chosen partly because it\nreproduces the table of Le et al. (2026). Measurements at\nPuijo alone would suggest a higher value.",
        "N for maritime, alpine and Antarctic sites is an estimate.",
        "The laser beam is treated as round; the real one is wider in\none direction. A 10 % wider beam changes ηS by ≤ 0.4 %.",
        "The height in the table is the cloud base. The calibration uses\nthe signal peak, tens of metres higher: an effect of at most 1 %.",
    ]
    y = 0.79
    for t in notes:
        fig.text(0.05, y, "•", fontsize=15, va="top")
        fig.text(0.065, y, t, fontsize=15, va="top", linespacing=1.4)
        y -= 0.0375 * (t.count("\n") + 1) + 0.021
    fig.text(0.59, 0.85, "Settings", fontsize=19, weight="bold", va="top")
    rows = [
        ("Wavelength", f"{inst['wavelength_m'] * 1e9:.2f} nm"),
        ("Laser beam, half-width", f"{inst['divergence_rad'] * 1e3:g} mrad"),
        ("Field of view, half-width", f"{inst['fov_half_width_rad'] * 1e3:g} mrad"),
        ("Refractive index of water", f"{m['water']['refractive_index_real']:.4f}"),
        ("Size distribution", f"gamma, μ = {a['mu']:g}"),
        (
            "Droplet radius at 100 m",
            f"{a['r_eff_100_um'][0]:g}–{a['r_eff_100_um'][1]:g} µm",
        ),
        ("Water", "Γ ≤ Γad of the profile"),
        ("Optical depth of the cloud", f"{a['optical_depth_max']:g}"),
        ("Layer thickness", f"{m['grid']['gate_m']:g} m or less"),
        ("Heights", f"{e['n_heights']}, every {a['height_step_m'][d['alg']]:g} m"),
        ("Simulations", f"{e['runs']:,}"),
        ("Model", f"Multiscatter {m['multiscatter']['version']}"),
        ("Algorithm", d["alg"]),
    ]
    for j, (p, q) in enumerate(rows):
        y = 0.775 - j * 0.047
        fig.text(0.59, y, p, fontsize=15, color=MUTED, va="center")
        fig.text(0.795, y, q, fontsize=15, va="center")
    fig.text(
        0.59,
        0.16,
        "Donovan et al. (2015), Atmos. Meas. Tech. 8, 237\nHogan (2006; 2008); Hogan and Battaglia (2008): Multiscatter\nLe et al. (2026), Atmos. Meas. Tech. 19, 4923",
        fontsize=12.5,
        color=MUTED,
        va="top",
        linespacing=1.5,
    )
    return fig


SLIDES = [
    s_overview,
    s_why,
    s_cloud,
    s_number,
    s_adiabatic,
    s_rate,
    s_spread,
    s_limits,
    s_mie,
    s_layers,
    s_multiple,
    s_signal,
    s_causes,
    s_extremes,
    s_heights,
    s_types,
    s_uncertain,
    s_caveats,
]


def main():
    d = load()
    out = config.data_root() / d["x"]["output"]
    with plt.rc_context(STYLE), config.atomic_path(out) as tmp:
        with PdfPages(tmp, metadata={"Title": "How the etaS envelope is made"}) as pdf:
            for i, f in enumerate(SLIDES, 1):
                fig = f(d, i)
                typeset(fig)
                pdf.savefig(fig, dpi=config.load("figures")["dpi"])
                plt.close(fig)
    print("saved", out)


if __name__ == "__main__":
    main()
