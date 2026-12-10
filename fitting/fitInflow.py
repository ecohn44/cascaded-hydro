"""Fit and audit the paper-aligned release-only inflow model.

This is the single maintained inflow-fitting entry point.  It replaces the
earlier reconstruction, interpolation, candidate-comparison, and table-builder
scripts.  The selected model is deliberately small:

* response: the source inflow series at its native six-hour timestamps;
* mean: own inflow at the preceding six-hour observation plus upstream
  release at the paper's 10/2/4-hour travel lag;
* variance: ARCH(1) for the exogenous MCN boundary; release-and-ramp ARCH-X
  for the three downstream projects;
* estimation: water years 2018--22; holdout validation: 2023--25.

Run from the repository root:

    python fitting/fitInflow.py

The audit also fits a linearly reconstructed hourly version with the same
release-only equation.  That comparison is diagnostic only: the native fit
alone is exported to the controller.

Outputs are intentionally limited to:

    data/archx_params.csv                 active controller parameters
    validation/inflow_fit_summary.csv    fit and holdout audit
    validation/inflow_fit_report.md      manuscript-ready compact tables
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import jarque_bera, kurtosis, norm, skew
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score


UNITS = ("mcn", "jda", "tda", "bon")
SOURCE_NAMES = {
    "mcn": ("MCN", "mcnary"),
    "jda": ("JDA", "johnday"),
    "tda": ("TDA", "dalles"),
    "bon": ("BON", "bonneville"),
}
TRAVEL = {"jda": ("mcn", 10), "tda": ("jda", 2), "bon": ("tda", 4)}
TRAIN_YEARS = (2018, 2019, 2020, 2021, 2022)
TEST_YEARS = (2023, 2024, 2025)
ALPHA_CAP = 0.995
CMS_PER_KCFS = 28.316846592


# ---------------------------------------------------------------------------
# Source assembly

def read_sources(root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read native six-hour inflow and hourly total release for all projects."""
    inflows: list[pd.DataFrame] = []
    releases: list[pd.DataFrame] = []
    for lower in UNITS:
        upper, slug = SOURCE_NAMES[lower]
        raw = pd.read_csv(root / "data/raw/usace-flow" / f"{slug}.csv")
        raw["datetime"] = pd.to_datetime(raw["Date Time"], errors="coerce")
        q_col = f"{upper}.Flow-In.Inst.~6Hours.0.RFC-FCST [kcfs]"
        u_col = f"{upper}.Flow-Gen.Ave.1Hour.1Hour.CBT-REV [kcfs]"
        s_col = f"{upper}.Flow-Spill.Ave.1Hour.1Hour.CBT-REV [kcfs]"
        for column in (q_col, u_col, s_col):
            raw[column] = pd.to_numeric(raw[column], errors="coerce")

        q = raw[["datetime", q_col]].dropna().rename(
            columns={q_col: f"{lower}_inflow"}
        )
        inflows.append(q.groupby("datetime", as_index=False).mean(numeric_only=True))

        u = raw[["datetime", u_col, s_col]].dropna(subset=["datetime", u_col])
        u[f"{lower}_outflow"] = u[u_col] + u[s_col].fillna(0.0)
        u = u[["datetime", f"{lower}_outflow"]]
        releases.append(u.groupby("datetime", as_index=False).mean(numeric_only=True))

    inflow = inflows[0]
    release = releases[0]
    for frame in inflows[1:]:
        inflow = inflow.merge(frame, on="datetime", how="inner")
    for frame in releases[1:]:
        release = release.merge(frame, on="datetime", how="inner")
    return inflow.sort_values("datetime"), release.sort_values("datetime")


def build_fit_frame(inflow: pd.DataFrame, release: pd.DataFrame) -> pd.DataFrame:
    """Attach exact-lag hourly release level and one-hour ramp."""
    data = inflow.copy()
    release = release.set_index("datetime")
    for downstream, (upstream, lag_hours) in TRAVEL.items():
        lookup = pd.DatetimeIndex(
            data["datetime"] - pd.to_timedelta(lag_hours, unit="h")
        )
        outflow = release[f"{upstream}_outflow"]
        data[f"{downstream}_up_release"] = outflow.reindex(lookup).to_numpy()
        data[f"{downstream}_up_ramp"] = outflow.diff().abs().reindex(
            lookup
        ).to_numpy()
    dt = data["datetime"]
    data["season_year"] = dt.dt.year - (dt.dt.month <= 4)
    return data


def build_hourly_comparison(
    inflow: pd.DataFrame, release: pd.DataFrame
) -> pd.DataFrame:
    """Linearly reconstruct hourly inflow for the time-scale sensitivity test."""
    start = max(inflow["datetime"].min(), release["datetime"].min()).ceil("h")
    end = min(inflow["datetime"].max(), release["datetime"].max()).floor("h")
    index = pd.date_range(start, end, freq="h")
    hourly_inflow = (
        inflow.set_index("datetime").reindex(index)
        .interpolate(method="time", limit_area="inside")
    )
    hourly_release = release.set_index("datetime").reindex(index)
    data = hourly_inflow.join(hourly_release, how="left")
    for downstream, (upstream, lag_hours) in TRAVEL.items():
        data[f"{downstream}_up_release"] = data[f"{upstream}_outflow"].shift(
            lag_hours
        )
        data[f"{downstream}_up_ramp"] = data[f"{upstream}_outflow"].diff().abs().shift(
            lag_hours
        )
    data = data.rename_axis("datetime").reset_index()
    dt = data["datetime"]
    data["season_year"] = dt.dt.year - (dt.dt.month <= 4)
    return data


# ---------------------------------------------------------------------------
# Release-and-ramp ARCH-X

def fit_archx(
    residual: pd.Series, release: pd.Series, ramp: pd.Series, season: pd.Series
) -> dict:
    """Estimate omega, alpha, release gamma, and ramp gamma by Gaussian MLE."""
    e = residual.to_numpy(float)
    u = release.to_numpy(float)
    du = ramp.to_numpy(float)
    sy = season.to_numpy()
    reset = np.r_[True, sy[1:] != sy[:-1]]
    e2_lag = np.r_[0.0, e[:-1] ** 2]
    v0 = float(np.mean(e**2))
    u_min = float(u.min())
    u_range = float(u.max() - u_min) or 1.0
    ramp_min = float(du.min())
    ramp_range = float(du.max() - ramp_min) or 1.0
    z_u = (u - u_min) / u_range
    z_ramp = (du - ramp_min) / ramp_range
    has_release = np.ptp(u) > 0
    has_ramp = np.ptp(du) > 0
    n_gamma = int(has_release) + int(has_ramp)
    scale = np.array([v0, 1.0] + [v0] * n_gamma)
    n = int((~reset).sum())

    def objective(scaled: np.ndarray) -> float:
        theta = scaled * scale
        omega, alpha = theta[:2]
        variance = omega + alpha * e2_lag
        cursor = 2
        if has_release:
            variance = variance + theta[cursor] * z_u
            cursor += 1
        if has_ramp:
            variance = variance + theta[cursor] * z_ramp
        variance = np.where(reset, v0, variance)
        if np.any(~np.isfinite(variance)) or np.any(variance <= 0):
            return 1e20
        terms = np.log(2 * np.pi) + np.log(variance) + e**2 / variance
        return float(0.5 * terms[~reset].sum() / n)

    if n_gamma:
        starts = [[w, a] + [g] * n_gamma for w in (0.3, 0.8)
                  for a in (0.05, 0.3) for g in (0.05, 1.0)]
        bounds = [(1e-8, None), (0.0, ALPHA_CAP)] + [(0.0, None)] * n_gamma
    else:
        starts = [[w, a] for w in (0.3, 0.8) for a in (0.05, 0.3)]
        bounds = [(1e-8, None), (0.0, ALPHA_CAP)]

    results = [
        minimize(objective, start, method="L-BFGS-B", bounds=bounds,
                 options={"maxiter": 20000, "ftol": 1e-14, "gtol": 1e-10})
        for start in starts
    ]
    best = min(results, key=lambda result: result.fun)
    theta = best.x * scale
    cursor = 2
    gamma_release = float(theta[cursor]) if has_release else 0.0
    cursor += int(has_release)
    gamma_ramp = float(theta[cursor]) if has_ramp else 0.0
    return {
        "omega": float(theta[0]),
        "alpha": float(theta[1]),
        "gamma_release": gamma_release,
        "gamma_ramp": gamma_ramp,
        "release_min": u_min,
        "release_range": u_range,
        "ramp_min": ramp_min,
        "ramp_range": ramp_range,
        "sigma_DIU": np.sqrt(v0),
        "converged": bool(best.success),
    }


def evaluate_archx(frame: pd.DataFrame, model: dict) -> tuple[np.ndarray, np.ndarray]:
    """Return conditional sigma and standardized residuals for one split."""
    e = frame["residual"].to_numpy(float)
    z_u = np.maximum(
        (frame["release"].to_numpy(float) - model["release_min"])
        / model["release_range"],
        0.0,
    )
    z_ramp = np.maximum(
        (frame["ramp"].to_numpy(float) - model["ramp_min"])
        / model["ramp_range"],
        0.0,
    )
    sy = frame["season_year"].to_numpy()
    reset = np.r_[True, sy[1:] != sy[:-1]]
    e2_lag = np.r_[0.0, e[:-1] ** 2]
    variance = np.where(
        reset,
        model["sigma_DIU"] ** 2,
        model["omega"] + model["alpha"] * e2_lag
        + model["gamma_release"] * z_u
        + model["gamma_ramp"] * z_ramp,
    )
    sigma = np.sqrt(np.maximum(variance, 1e-12))
    return sigma, e / sigma


# ---------------------------------------------------------------------------
# Mean fit, validation, and compact exports

def fit_all(
    data: pd.DataFrame, model_name: str, own_lag_hours: int
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fit all projects and return summary rows and held-out correlations."""
    rows: list[dict] = []
    heldout_residuals: dict[str, pd.Series] = {}
    for unit in UNITS:
        target = data[f"{unit}_inflow"]
        own_lag = data.groupby("season_year")[f"{unit}_inflow"].shift(1)
        if unit == "mcn":
            release = pd.Series(0.0, index=data.index)
            ramp = pd.Series(0.0, index=data.index)
            design = pd.DataFrame({"own_lag": own_lag})
            valid = design.notna().all(axis=1) & target.notna()
            train = valid & data["season_year"].isin(TRAIN_YEARS)
            mean_model = LinearRegression().fit(design.loc[train], target.loc[train])
            prediction = pd.Series(np.nan, index=data.index)
            prediction.loc[valid] = np.maximum(
                0.0, mean_model.predict(design.loc[valid])
            )
            a0 = float(mean_model.intercept_)
            a1 = float(mean_model.coef_[0])
            b1 = 0.0
        else:
            release = data[f"{unit}_up_release"]
            ramp = data[f"{unit}_up_ramp"]
            design = pd.DataFrame({"own_lag": own_lag, "release": release})
            valid = design.notna().all(axis=1) & target.notna()
            train = valid & data["season_year"].isin(TRAIN_YEARS)
            mean_model = LinearRegression().fit(design.loc[train], target.loc[train])
            prediction = pd.Series(np.nan, index=data.index)
            prediction.loc[valid] = np.maximum(
                0.0, mean_model.predict(design.loc[valid])
            )
            a0 = float(mean_model.intercept_)
            a1, b1 = map(float, mean_model.coef_)

        residual = target - prediction
        valid = residual.notna() & release.notna() & ramp.notna()
        train = valid & data["season_year"].isin(TRAIN_YEARS)
        test = valid & data["season_year"].isin(TEST_YEARS)
        variance_train = pd.DataFrame({
            "residual": residual[train], "release": release[train],
            "ramp": ramp[train],
            "season_year": data.loc[train, "season_year"],
        })
        variance_test = pd.DataFrame({
            "residual": residual[test], "release": release[test],
            "ramp": ramp[test],
            "season_year": data.loc[test, "season_year"],
        })
        archx = fit_archx(
            variance_train["residual"], variance_train["release"],
            variance_train["ramp"],
            variance_train["season_year"],
        )
        sigma_test, standardized = evaluate_archx(variance_test, archx)
        variance_all = pd.DataFrame({
            "residual": residual[valid], "release": release[valid],
            "ramp": ramp[valid],
            "season_year": data.loc[valid, "season_year"],
        })
        sigma_all, _ = evaluate_archx(variance_all, archx)
        heldout_residuals[unit] = residual.where(test)

        # Standardized mean coefficients use the same training observations.
        y = target[train]
        x1 = own_lag[train]
        x2 = release[train]
        y_sd = float(y.std(ddof=0))
        a0_std = float((a0 + a1*x1.mean() + b1*x2.mean() - y.mean()) / y_sd)
        a1_std = float(a1 * x1.std(ddof=0) / y_sd)
        b1_std = float(b1 * x2.std(ddof=0) / y_sd) if unit != "mcn" else 0.0
        jb_p = float(jarque_bera(standardized).pvalue)
        probability_negative = norm.cdf(
            -prediction[valid].to_numpy() / sigma_all
        )

        rows.append({
            "model": model_name, "unit": unit.upper(),
            "a0": a0, "a1": a1, "b1": b1,
            "a0_standardized": a0_std, "a1_standardized": a1_std,
            "b1_standardized": b1_std,
            "own_lag_hours": own_lag_hours,
            "travel_lag_hours": np.nan if unit == "mcn" else TRAVEL[unit][1],
            "test_R2": r2_score(target[test], prediction[test]),
            "omega": archx["omega"], "alpha": archx["alpha"], "beta": 0.0,
            "gamma_release": archx["gamma_release"],
            "gamma_ramp": archx["gamma_ramp"],
            "sigma_DIU": archx["sigma_DIU"],
            "release_min": archx["release_min"],
            "release_range": archx["release_range"],
            "ramp_min": archx["ramp_min"],
            "ramp_range": archx["ramp_range"],
            "omega_norm": archx["omega"] / archx["sigma_DIU"]**2,
            "gamma_norm": archx["gamma_release"] / archx["sigma_DIU"]**2,
            "gamma_ramp_norm": archx["gamma_ramp"] / archx["sigma_DIU"]**2,
            "coverage_95": np.mean(np.abs(standardized) <= 1.959964),
            "standardized_acf1": pd.Series(standardized).autocorr(1),
            "standardized_skew": skew(standardized),
            "standardized_excess_kurtosis": kurtosis(standardized),
            "jarque_bera_p": jb_p,
            "max_probability_negative": float(probability_negative.max()),
            "n_train": len(variance_train), "n_test": len(variance_test),
            "converged": archx["converged"],
        })

    residual_frame = pd.DataFrame(heldout_residuals).dropna()
    correlation = residual_frame.corr()
    correlation.index = correlation.index.str.upper()
    correlation.columns = correlation.columns.str.upper()
    return pd.DataFrame(rows), correlation


def active_parameters(summary: pd.DataFrame) -> pd.DataFrame:
    """Return exactly the controller-facing release-and-ramp schema."""
    columns = [
        "unit", "a0", "a1", "b1", "own_lag_hours", "travel_lag_hours",
        "omega", "alpha", "beta", "gamma_release", "gamma_ramp", "sigma_DIU",
        "release_min", "release_range", "ramp_min", "ramp_range",
        "n_train", "n_test",
    ]
    active = summary[summary["model"].eq("native_6h")][columns].copy()
    active["travel_lag_hours"] = active["travel_lag_hours"].fillna(0).astype(int)
    assert summary["converged"].all(), "one or more ARCH-X fits did not converge"
    return active


def report(summary: pd.DataFrame, correlation: pd.DataFrame) -> str:
    """Build the only human-readable fitting artifact."""
    native = summary[summary["model"].eq("native_6h")]
    hourly = summary[summary["model"].eq("hourly_linear")].set_index("unit")
    lines = [
        "# Native six-hour release-and-ramp inflow fit", "",
        "Train: water years 2018-22. Holdout: 2023-25. Inflow remains at its "
        "native six-hour timestamps; upstream hourly release is sampled at the "
        "paper's exact 10/2/4-hour travel lags. Ramp is the absolute one-hour "
        "change in upstream total outflow at the same lagged timestamp.", "",
        "The source field is labelled `RFC-FCST`; confirm external provenance "
        "before describing it as a USGS observation.", "",
        "## Mean model", "",
        "| Unit | a0 (kcfs) | a1 | b1 | Travel lag (h) | Test R² |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for _, row in native.iterrows():
        lag = "-" if pd.isna(row.travel_lag_hours) else str(int(row.travel_lag_hours))
        lines.append(
            f"| {row.unit} | {row.a0:.3f} | {row.a1:.3f} | {row.b1:.3f} | "
            f"{lag} | {row.test_R2:.3f} |"
        )
    lines += ["", "## ARCH-X model", "",
              "| Unit | omega* | alpha | gamma release* | gamma ramp* | sigma DIU (kcfs) | cov95 |",
              "|---|---:|---:|---:|---:|---:|---:|"]
    for _, row in native.iterrows():
        lines.append(
            f"| {row.unit} | {row.omega_norm:.3f} | {row.alpha:.3f} | "
            f"{row.gamma_norm:.3f} | {row.gamma_ramp_norm:.3f} | "
            f"{row.sigma_DIU:.2f} | {row.coverage_95:.3f} |"
        )
    lines += ["", "## Time-scale comparison", "",
              "The hourly rows are a sensitivity test only and are not exported "
              "to the controller.", "",
              "| Unit | Native R² | Hourly R² | Native sigma | Hourly sigma | Native ramp gamma* | Hourly ramp gamma* |",
              "|---|---:|---:|---:|---:|---:|---:|"]
    for _, row in native.iterrows():
        other = hourly.loc[row.unit]
        lines.append(
            f"| {row.unit} | {row.test_R2:.3f} | {other.test_R2:.3f} | "
            f"{row.sigma_DIU:.2f} | {other.sigma_DIU:.2f} | "
            f"{row.gamma_ramp_norm:.3f} | {other.gamma_ramp_norm:.3f} |"
        )
    lines += ["",
              "The hourly fit is not a valid bridge: deterministic interpolation "
              "makes adjacent values nearly identical, reducing sigma to about "
              "1.35 kcfs and materially changing the fitted exogenous effects.", "",
              "## Gate", "",
              "All eight optimizations converged. Native holdout coverage is "
              f"{native.coverage_95.min():.3f}-{native.coverage_95.max():.3f}; "
              "the largest modeled negative-inflow probability is "
              f"{100*native.max_probability_negative.max():.3f}%.", "",
              "Holdout residual correlation:", "", "```",
              correlation.to_string(float_format=lambda value: f"{value:.3f}"),
              "```", ""]
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.root.resolve()
    validation = root / "validation"
    validation.mkdir(exist_ok=True)

    inflow, release = read_sources(root)
    native, correlation = fit_all(
        build_fit_frame(inflow, release), "native_6h", 6
    )
    hourly, _ = fit_all(
        build_hourly_comparison(inflow, release), "hourly_linear", 1
    )
    summary = pd.concat([native, hourly], ignore_index=True)
    active = active_parameters(summary)
    active.to_csv(root / "data/archx_params.csv", index=False, float_format="%.10g")
    summary.to_csv(validation / "inflow_fit_summary.csv", index=False,
                   float_format="%.10g")
    text = report(summary, correlation)
    (validation / "inflow_fit_report.md").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
