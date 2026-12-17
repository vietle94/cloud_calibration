"""Compare the recreated eta*S envelope with the old hard-coded table."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from cl61_calibration import config  # noqa: E402
from cl61_calibration.multiscatter.envelope import read, reference_table  # noqa: E402


def comparison_table(path=None) -> pd.DataFrame:
    """New envelope interpolated to the old table's heights (comparison only)."""
    h, lo, up = read(path)
    h0, lo0, up0 = reference_table()
    lo_n, up_n = np.interp(h0, h, lo), np.interp(h0, h, up)
    return pd.DataFrame(
        {
            "height_m": h0,
            "lower_old": lo0,
            "lower_new": lo_n,
            "lower_diff_pct": 100 * (lo_n - lo0) / lo0,
            "upper_old": up0,
            "upper_new": up_n,
            "upper_diff_pct": 100 * (up_n - up0) / up0,
        }
    )


def compare(path=None):
    """Print the table, write CSV and figure to DATA_ROOT/results/validation/."""
    t = comparison_table(path)
    out = config.data_root() / "results" / "validation"
    with pd.option_context(
        "display.float_format", "{:.2f}".format, "display.width", 120
    ):
        print(t.to_string(index=False))
    rms = lambda d: float(np.sqrt(np.mean(d**2)))  # noqa: E731
    print(
        f"rms difference: lower {rms(t.lower_diff_pct):.2f} %, upper {rms(t.upper_diff_pct):.2f} %"
    )
    with config.atomic_path(out / "etaS_envelope_comparison.csv") as tmp:
        t.to_csv(tmp, index=False, float_format="%.4f")

    h, lo, up = read(path)
    fig, ax = plt.subplots(1, 2, figsize=(10, 5), constrained_layout=True)
    ax[0].fill_betweenx(
        h, lo, up, color="tab:blue", alpha=0.3, label="new (Multiscatter, v1.0)"
    )
    ax[0].plot(t.lower_old, t.height_m, "k.--", label="old table")
    ax[0].plot(t.upper_old, t.height_m, "k.--")
    ax[0].set_xlabel(r"$\eta S$ (sr)")
    ax[0].set_ylabel("Cloud height (m)")
    ax[0].legend()
    ax[0].grid()
    ax[1].plot(t.lower_diff_pct, t.height_m, "o-", label="lower bound")
    ax[1].plot(t.upper_diff_pct, t.height_m, "s-", label="upper bound")
    ax[1].axvline(0, color="k", lw=0.8)
    ax[1].set_xlabel("new - old (%)")
    ax[1].legend()
    ax[1].grid()
    with config.atomic_path(out / "etaS_envelope_comparison.png") as tmp:
        fig.savefig(tmp, dpi=300, format="png")
    plt.close(fig)
    print(f"wrote {out}/etaS_envelope_comparison.{{csv,png}}")
    return t
