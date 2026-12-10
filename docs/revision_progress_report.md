# Revision progress report

Concise record of decisions, evidence, and paper-result impacts for the final
revision due **3 January 2027**.

## Baseline

- Branch: `inflow-audit`
- Commit: `4ed5079237789289427c5eb32d9b708143bfa8f9`
- Manuscript: 4 Dec 2026, 12 pages
- Manuscript SHA-256: `9a8c9eb6f47a0e36dfabf21edac43a5c1094af18ae87de6db792698575aa1f2a`
- Primary issue: Reviewer 2, Comment 2.1(c), nonnegative inflow support

## Paper/code alignment

| Topic | Manuscript | Code/results | Status |
|---|---|---|---|
| Inflow | Total inflow; paper-form mean; Gaussian ARCH-X | Local AR(1) world plus routed release | Mismatch |
| Travel lags | Table II: 10/2/4 h; text: 10/3/4 h | 1/0/2 h | Mismatch |
| Chance constraint | Two-sided; `epsilon/(2n)` | Headline runs are lower-only | Mismatch |
| Storage floor | P10 | P20 | Mismatch |

## Decision log

| ID | Date | Status | Decision/evidence | Paper/result impact |
|---|---|---|---|---|
| R1 | 7 Dec | Decided | Preserve the current implementation as the comparison baseline. | None yet. |
| R2 | 7 Dec | Validated | `BPA_INFLOW_TH0000400` found 1,061 negative total-inflow project-hours across all 20 jobs; minimum -93.05 kcfs. | Comment 2.1(c) requires correction. |
| R3 | 7 Dec | Validated | The storage projection fired zero times and does not enforce nonnegative total inflow. | Do not cite it as the 2.1(c) remedy. |
| R4 | 7 Dec | Decided | Validate observed-inflow reconstruction before changing fits or simulation behavior. | No result change during audit. |
| R5 | 7 Dec | Validated | `fitInflowFullYear.py` uses a 1 kaf storage span; documented usable spans are 68.5-256.4 kaf. | Material reconstruction error. |
| R6 | 7 Dec | Proposed | Keep existing paper fits if reconstruction corrections are immaterial at pre-agreed precision. | Pending audit. |
| R7 | 7 Dec | Decided | Use the paper's affine forebay inversion clipped to `[0,R]`; the paper is the modeling ground truth. | Reconstruction candidate selected; no refit yet. |
| R8 | 7 Dec | Validated | `data-dict.xlsx` forebay envelopes broadly contain the paper model; BON model maximum is 0.40 ft higher, while observed BON remains below the source maximum. | Keep paper parameters and disclose approximation if needed. |
| R9 | 7 Dec | Decided | Rebuild the 2.1(c) support test directly on the paper-form Gaussian total-inflow model. | Exclude simulation backend artifacts from this test. |
| R10 | 7 Dec | Validated | Direct paper-affine hourly reconstruction fails as a fitting replacement: holdout R² falls 0.14-0.51 and sigma rises about 3-7x. | Do not promote candidate parameters. |
| R11 | 7 Dec | Testing | Six-hour `RFC-FCST` inflow is nonnegative; step and linear interpolation fit well but introduce different temporal artifacts. | Confirm provenance and native-frequency behavior before selection. |
| R12 | 7 Dec | Validated | Current Table II mean coefficients reproduce from the real-data reconstruction; Table III ARCH-X parameters come from the separate simulation-input chain. | The reported tables mix two inflow chains; six-hour data are not in the current reproduction path. |
| R13 | 7 Dec | Validated | Native six-hour fit passes the initial gate: test R² 0.983-0.987, sigma about 8 kcfs, positive downstream `b1`, near-nominal coverage, negligible negative support. | Best candidate so far; provenance and table reconciliation remain. |
| R14 | 7 Dec | Validated | Table II reproduces from hourly `paperform`; Table III combines normalized simulation-chain parameters with real-data `ridge24` coverage. Native differences are not unit normalization. | Adopting native fit requires replacing both tables and hourly-sample claims. |
| R15 | 7 Dec | Proposed | Report native mean coefficients in raw units and ARCH-X coefficients normalized by `sigma_DIU²`; retain raw and fully standardized tables as audit support. | Update equations to a 6 h own lag; the variance form is resolved in R16. |
| R16 | 7 Dec | Validated | Remove release ramp from the candidate ARCH-X fit; retain only upstream release as stated in manuscript Eq. (4c). | All four fits converged; holdout coverage is 0.950-0.959 and maximum modeled negative-inflow probability is 0.020%. Active production files remain unchanged. |
| R17 | 7 Dec | Validated | Promote the validated release-only coefficients into `data/archx_params.csv` and remove ramp coefficients from the active ARCH-X evaluator. | Generated parameters match exactly; Python tests pass 3/3; MATLAB Tier 1 passes 11/11; a 48 h Gurobi DIU/DDU smoke completes with zero negative total-inflow hours, projection, or emergency correction. The native 6 h fit versus hourly dispatch clock remains an explicit approximation to resolve before final results. |
| R18 | 7 Dec | Decided | Maintain one inflow fitter and three generated fit artifacts; record rejected alternatives in this log instead of retaining parallel scripts and test outputs. | Consolidated to `fitting/fitInflow.py`; added the rule to `AGENTS.md`; removed superseded revision fitters, candidate folders, and the redundant Python structural test. |
| R19 | 7 Dec | Validated | Test linear hourly reconstruction as a bridge between the native 6 h fit and hourly dispatch, using the identical release-only equation and train/test years. | Reject the bridge: interpolation raises R² to 0.999-1.000, shrinks sigma from about 8.0 to 1.34-1.38 kcfs, and reduces downstream normalized gamma from 0.91-1.59 to 0.04-0.13. Native parameters remain active. |
| R20 | 7 Dec | Decided | Apply the native 6 h release-only coefficients at every hourly simulation step. | Deliberate paper-aligned simulation approximation; no interpolation and no separate 6 h controller clock. The active controller already implements this, so no code change is required. |
| R21 | 7 Dec | Validated | Remove the unused binned ramp-sigma implementation and make release-only ARCH-X the sole inflow uncertainty path. | Removed `SigmaModel`, `sigMid/sigSd` plumbing, alternate world/evaluator branches, and the redundant standalone inflow test. MATLAB Tier 1 passes 11/11; the 48 h DIU/DDU Gurobi smoke has zero negative total-inflow hours, projection, or emergency correction; minimum raw inflow is 59.572/55.441 kcfs. Ready for the headline grid. |
| R22 | 7 Dec | Ready | Configure the existing headline runner for the revision comparison. | `reproduce/headlineGrid.m` now runs only the paper's chosen theta=400 under tag `BPA_HL2_R2_TH0000400`, resumes safely, and writes `headline_ssh_comparison.csv` against the original SSH headline metrics, including negative raw/real total-inflow counts and the minimum raw inflow. |
| R23 | 8 Dec | Failed gate | Full-year revision headline completed 96/96 jobs. | Energy changes by at most 0.054% and revenue by 0.157%, but SSH lower IVI falls 78-90% and curtailment 42-84%. Every SSH condition still contains negative total inflow: 12-14 project-hours across four scenarios, minimum about -37.64 kcfs. The cause is a remaining two-chain mismatch: release-only variance was promoted, but hourly world/forecast means still use the legacy local-inflow AR coefficients from `inputs.mat` rather than the fitted paper-form total-inflow mean. Resolve before P10. |
| R24 | 8 Dec | Implemented; MATLAB gate pending | Forecast, LP balance and realized world now use the same fitted total-inflow mean, travel lags and release-only ARCH-X variance from `archx_params.csv`. | Added an exact reconstruction assertion to the existing 48-hour smoke test and a four-project annual inflow plot to the headline runner. New full-year tag: `BPA_HL2_R3_TH0000400`. |
| R26 | 10 Dec | Implemented; MATLAB gate pending | Restore one paper-motivated ramp covariate to the native 6 h ARCH-X fit and apply the identical equation in forecast and realized-world code. | Native normalized ramp effects are 1.120 (JDA), 1.750 (TDA), and 0.409 (BON), far below the legacy 5.168, 10.725, and 8.786. The legacy CSV first appears without a generating fitter; the contemporaneous notebook reports ramp coefficients only about 30.7, 27.9, and 30.7 rather than 307.8, 670.3, and 608.7. Do not tune the new fit to recover the prior DDU advantage. New full-year tag: `BPA_HL2_R4_TH0000400`. |
| R25 | 8 Dec | Implemented; MATLAB gate pending | The one-scenario annual test exposed a recursively simulated MCN random walk: both policies failed at hour 1114 with the same 0.3872 kaf deficit. MCN is now the common observed headwater boundary; its six-hour AR(1) mean and ARCH(1) variance are fitted with `b1=gamma=beta=0` and used identically under DIU/DDU. | Updated MCN fit: `a0=0.9068`, `a1=0.9942`, `omega=57.0120`, `alpha=0.1134`, `sigma=8.0267`; downstream fits unchanged. Rerun the 48-hour gate, then the same annual two-job check. |

## Current evidence

- Diagnostic configuration: WY2024, `theta=400`, `epsilon=0.05`, BON,
  10 paired scenarios, DIU/DDU, P20.
- DIU: 545 negative project-hours; DDU: 516.
- Added diagnostics changed no behavior: 8/8 comparable headline rows matched.
- The paired diagnostic bank is approximately Gaussian; negative inflow is
  not dependent on the separate heavy-tailed `conditioned_shocks.mat` path.

## Active work: inflow reconstruction audit

Do not overwrite fitted inputs or results. Independently calculate:

```text
release = generation flow + spill
storage_kaf = physical conversion from forebay elevation
inflow = release + delta(storage_kaf) / KAF
```

Check units, storage ranges, timestamps, gaps, water-year boundaries, mass
balance, negative values, and agreement with the existing `fullyear_*` files.

Audit outputs:

```text
validation/inflow_reconstruction_summary.csv
validation/inflow_reconstruction_comparison.csv
validation/inflow_reconstruction_report.md
```

Gate: **observed MCN boundary implemented; 48-hour and annual MATLAB gates pending**.

## Experiment log

| Experiment | Commit/configuration | Outcome | Paper impact | Decision |
|---|---|---|---|---|
| `BPA_INFLOW_TH0000400` | `4ed5079`; WY2024; BON; 10 scenarios; DIU/DDU; P20 | 1,061 negative project-hours; baseline parity 8/8 | Reviewer 2.1(c) | Baseline evidence |
| Inflow reconstruction audit | Raw USACE files; `inputs.mat`; no fit changes | Current span 1 kaf; corrected span 68.5-256.4 kaf | Fig. 5; Tables II-III; Section II-A/IV-B | Validate candidate before refit |
| Paper-form support test | `fullyear_paperform.csv`; analytic Gaussian probability | Directly evaluates `P(q<0)` without controller or scenario bank | Reviewer 2.1(c) | Paper-faithful diagnostic |
| Paper-aligned candidate fit | Corrected affine storage; 2018-22 train; 2023-25 test | Failed direct-replacement gate; about 4,006 expected negative draws | Tables II-III would change materially | Reject raw candidate |
| Six-hour inflow candidates | Forward step and linear interpolation; same paper-form fit | Both remove negative support; step concentrates errors at updates, linear weakens DDU coefficients | Section II/Table II-III | Native-frequency test next |
| Native six-hour release-only fit | Six-hour response; exact 10/2/4-hour upstream-release samples; no ramp covariate | Initial gate passed; no interpolated response values; deterministic rerun | Section II/Table II-III | Confirm source, then promote and purge active ramp path |
| Release-only MATLAB integration | WY2024 slice; 48 h; BON; DIU/DDU; ARCH-X; McCormick | Tier 1 11/11; zero negative total-inflow hours; zero projection/emergency correction; DDU energy 1.406% below DIU | Controller integration only; not paper-result evidence | Pass; test time-scale bridge next |

## Update template

```text
### YYYY-MM-DD - title
- ID/status:
- Decision and evidence:
- Files changed:
- Validation:
- Result impact:
- Paper/reviewer impact:
- Next action:
```
