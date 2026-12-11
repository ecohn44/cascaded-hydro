# Six-hour mean with paper ARCH-X variance

Train: water years 2018-22. Holdout: 2023-25. Inflow remains at its native six-hour timestamps; upstream hourly release is sampled at the paper's exact 10/2/4-hour travel lags. Ramp is the absolute one-hour change in upstream total outflow at the same lagged timestamp.

The source field is labelled `RFC-FCST`; confirm external provenance before describing it as a USGS observation.

## Mean model

| Unit | a0 (kcfs) | a1 | b1 | Travel lag (h) | Test R² |
|---|---:|---:|---:|---:|---:|
| MCN | 0.907 | 0.994 | 0.000 | - | 0.985 |
| JDA | 0.913 | 0.904 | 0.094 | 10 | 0.987 |
| TDA | 1.056 | 0.911 | 0.085 | 2 | 0.983 |
| BON | 1.322 | 0.892 | 0.112 | 4 | 0.986 |

## Controller ARCH-X model

The controller uses the exact variance parameters preserved from the model that produced the manuscript results. The reported gamma is the sum of the two stored terms after normalization.

| Unit | omega* | alpha | gamma release* | gamma ramp* | gamma reported* | sigma DIU (kcfs) |
|---|---:|---:|---:|---:|---:|---:|
| MCN | 0.632 | 0.441 | 0.000 | 0.000 | 0.000 | 14.02 |
| JDA | 0.447 | 0.239 | 0.000 | 5.168 | 5.168 | 7.72 |
| TDA | 0.100 | 0.061 | 0.239 | 10.486 | 10.725 | 8.00 |
| BON | 0.190 | 0.352 | 0.191 | 8.595 | 8.786 | 8.42 |

## Native six-hour ARCH-X diagnostic

These variance fits are retained for validation only and are not exported to the controller.

| Unit | omega* | alpha | gamma release* | gamma ramp* | sigma DIU (kcfs) | cov95 |
|---|---:|---:|---:|---:|---:|---:|
| MCN | 0.885 | 0.113 | 0.000 | 0.000 | 8.03 | 0.960 |
| JDA | 0.494 | 0.205 | 0.865 | 1.120 | 7.95 | 0.957 |
| TDA | 0.400 | 0.186 | 1.453 | 1.750 | 8.07 | 0.946 |
| BON | 0.572 | 0.175 | 0.961 | 0.409 | 7.86 | 0.951 |

## Time-scale comparison

The hourly rows are a sensitivity test only and are not exported to the controller.

| Unit | Native R² | Hourly R² | Native sigma | Hourly sigma | Native ramp gamma* | Hourly ramp gamma* |
|---|---:|---:|---:|---:|---:|---:|
| MCN | 0.985 | 1.000 | 8.03 | 1.34 | 0.000 | 0.000 |
| JDA | 0.987 | 1.000 | 7.95 | 1.37 | 1.120 | 0.000 |
| TDA | 0.983 | 0.999 | 8.07 | 1.38 | 1.750 | 0.000 |
| BON | 0.986 | 1.000 | 7.86 | 1.35 | 0.409 | 0.372 |

The hourly fit is not a valid bridge: deterministic interpolation makes adjacent values nearly identical, reducing sigma to about 1.35 kcfs and materially changing the fitted exogenous effects.

## Native-fit diagnostic gate

All eight diagnostic optimizations converged. Native holdout coverage is 0.946-0.960; the largest modeled negative-inflow probability is 0.014%. These diagnostics describe the native six-hour variance fit, not the hybrid controller variance preserved from the paper.

Holdout residual correlation:

```
      MCN   JDA   TDA   BON
MCN 1.000 0.643 0.507 0.426
JDA 0.643 1.000 0.713 0.647
TDA 0.507 0.713 1.000 0.830
BON 0.426 0.647 0.830 1.000
```
