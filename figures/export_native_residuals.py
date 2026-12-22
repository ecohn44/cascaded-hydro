"""Reconstruct Figure 1's native six-hour residual series from saved audit fits.

Run from any directory with the Python environment used by fitting/fitInflow.py.
The output is a figure-only CSV; controller inputs and fitted parameters are
never rewritten.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "fitting"))
from fitInflow import (TEST_YEARS, TRAIN_YEARS, TRAVEL, build_fit_frame,
                       evaluate_archx, read_sources)


def main():
    params = pd.read_csv(ROOT / "validation/inflow_fit_summary.csv")
    params = params.loc[params.model.eq("native_6h")].set_index("unit")
    inflow, release = read_sources(ROOT)
    frame = build_fit_frame(inflow, release)
    out = frame[["datetime", "season_year"]].copy()
    out["split"] = np.select(
        [frame.season_year.isin(TRAIN_YEARS), frame.season_year.isin(TEST_YEARS)],
        ["train", "test"], default="other",
    )

    for unit in TRAVEL:
        name = unit.upper()
        model = params.loc[name].to_dict()
        flow = frame[f"{unit}_inflow"]
        lag = frame.groupby("season_year")[f"{unit}_inflow"].shift(1)
        upstream = frame[f"{unit}_up_release"]
        ramp = frame[f"{unit}_up_ramp"]
        predicted = np.maximum(0.0, model["a0"] + model["a1"] * lag
                               + model["b1"] * upstream)
        residual = flow - predicted
        variance_frame = pd.DataFrame({
            "residual": residual, "release": upstream, "ramp": ramp,
            "season_year": frame.season_year,
        }).dropna()
        sigma, _ = evaluate_archx(variance_frame, model)
        out[f"{name}_residual"] = residual
        out[f"{name}_up_release"] = upstream
        out[f"{name}_up_ramp"] = ramp
        out[f"{name}_sigma_archx"] = pd.Series(sigma, index=variance_frame.index)

    destination = ROOT / "figures_out/figure1_native_6h.csv"
    destination.parent.mkdir(exist_ok=True)
    out.to_csv(destination, index=False)
    print(f"Wrote {destination}")


if __name__ == "__main__":
    main()
