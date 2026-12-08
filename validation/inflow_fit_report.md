# Native six-hour release-only inflow fit

Train: water years 2018-22. Holdout: 2023-25. Inflow remains at its native six-hour timestamps; upstream hourly release is sampled at the paper's exact 10/2/4-hour travel lags. No ramp covariate is fitted.

The source field is labelled `RFC-FCST`; confirm external provenance before describing it as a USGS observation.

## Mean model

| Unit | a0 (kcfs) | a1 | b1 | Travel lag (h) | Test R² |
|---|---:|---:|---:|---:|---:|
| MCN | 0.000 | 1.000 | 0.000 | - | 0.985 |
| JDA | 0.913 | 0.904 | 0.094 | 10 | 0.987 |
| TDA | 1.056 | 0.911 | 0.085 | 2 | 0.983 |
| BON | 1.322 | 0.892 | 0.112 | 4 | 0.986 |

## ARCH-X model

| Unit | omega* | alpha | gamma* | sigma DIU (kcfs) | cov95 |
|---|---:|---:|---:|---:|---:|
| MCN | 0.884 | 0.115 | 0.000 | 8.04 | 0.959 |
| JDA | 0.588 | 0.199 | 0.913 | 7.95 | 0.959 |
| TDA | 0.441 | 0.195 | 1.585 | 8.07 | 0.950 |
| BON | 0.612 | 0.174 | 0.954 | 7.86 | 0.952 |

## Time-scale comparison

The hourly rows are a sensitivity test only and are not exported to the controller.

| Unit | Native R² | Hourly R² | Native sigma | Hourly sigma | Native gamma* | Hourly gamma* |
|---|---:|---:|---:|---:|---:|---:|
| MCN | 0.985 | 1.000 | 8.04 | 1.34 | 0.000 | 0.000 |
| JDA | 0.987 | 1.000 | 7.95 | 1.37 | 0.913 | 0.126 |
| TDA | 0.983 | 0.999 | 8.07 | 1.38 | 1.585 | 0.112 |
| BON | 0.986 | 1.000 | 7.86 | 1.35 | 0.954 | 0.036 |

The hourly fit is not a valid bridge: deterministic interpolation makes adjacent values nearly identical, reducing sigma to about 1.35 kcfs and largely removing the fitted release effect.

## Gate

All eight optimizations converged. Native holdout coverage is 0.950-0.959; the largest modeled negative-inflow probability is 0.020%.

Holdout residual correlation:

```
      MCN   JDA   TDA   BON
MCN 1.000 0.640 0.505 0.423
JDA 0.640 1.000 0.713 0.647
TDA 0.505 0.713 1.000 0.830
BON 0.423 0.647 0.830 1.000
```
