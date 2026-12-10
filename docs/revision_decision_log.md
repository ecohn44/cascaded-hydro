# TSTE-00904-2026.R1 — Revision decision log (Reviewer 2, Comment 2.1)

Working document. Tracks what was checked, what was decided, and what is still open.
Status keys: ✅ decided · ⏳ open · ⚠️ needs attention.
Last updated: 7 Dec 2026.

---

## 1. The comments being answered

- **2.1(a)** Justify the Gaussian assumption in eq. (1); the reviewer points to periodic autoregressive models with log-normal residuals.
- **2.1(b)** Explain precisely how Gaussian mixtures or other families enter the solution method (SSH, Bonferroni), or qualify the claim.

**Strategy agreed:** change as little of the framework and results as possible; present real-world evidence in Section II, and keep the Section IV simulation as a deliberate simplification of it.

---

## 2. The two inflow chains (they are different models)

| | **Real-world chain** (Section II) | **Simulation chain** (Section IV) |
|---|---|---|
| Target | total inflow | local inflow (total − routed upstream release) |
| Mean model | Table II: paper-form `a0 + a1 q(t−1) + b1 u(t−τ)`; Fig. 1 / cov95: ridge24 (24 own lags + 3 release lags) | AR(1) on local inflow, per-year coefficients in `inputs.mat`; routing enters through the mass balance (β fixed at 1) |
| Travel times τ (JDA/TDA/BON) | 10 / 2 / 4 h | 1 / 0 / 2 h (`dataload.m`, `C.lag`) |
| Variance model | ARCH-X, γ/σ̄² ≈ 1.1–1.4 (ridge24) | ARCH-X, γ/σ̄² = 5.2 / 10.7 / 8.8 (`archx_params.csv`) |
| Fit sample | train 2018–22, test 2023–25 | all 8 water years (70,080 h), no split |
| Source | `fitting/fitInflowFullYear.py` → `data/fullyear_*.csv` | `data/inputs.mat` → `data/archx_params.csv` |
| Verified | ✅ reproduces Table II and Table III cov95 exactly | ✅ `archx_params.csv` reproduces exactly (MLE optimum); AR(1) coefficients themselves cannot be regenerated |

Bridge (agreed framing): Section II shows decision-dependent uncertainty exists in real data; Section IV simplifies routing (β = 1) and amplifies the release effect (γ 5–40× larger) to give the controller more protection.

---

## 3. Decisions made

| # | Decision | Status | Notes |
|---|---|---|---|
| D1 | Keep the mean forecast as past inflow + upstream release (eq. 2) | ✅ | |
| D2 | Two chains kept separate; simulation results not rerun to unify them | superseded | R2 revision now prioritizes paper/code consistency |
| D3 | Table II stays paper-form; TDA τ corrected 3 → 2 in the paper | ✅ | code always used 2 |
| D4 | Fig. 1 and Table III cov95 use ridge24 (real-world) | ✅ | cov95 unchanged at 3 decimals |
| D5 | Table III ω, α, γ remain the old simulation parameters | superseded | replaced by the validated native 6 h release-only candidate |
| D6 | `archx_params.csv`, `inputs.mat` untouched | superseded | `archx_params.csv` promoted on the revision branch; `inputs.mat` remains untouched |
| D7 | Candidate distributions: Normal (benchmark), 3-parameter log-normal, Gaussian mixture | ✅ | per postdoc |
| D8 | Mixture uses K = 2 | ✅ (pending advisor) | BIC prefers 3–4 on pooled data, but K = 3 adds ≤ 0.02 test log-lik per hour; K = 2 captures nearly all of the gain over the Normal |
| D9 | Correlation R = I in the controller this round | ✅ | real-world residual correlations (0.13–0.56) reported as a limitation |
| D10 | Simulate Normal, log-normal and GMM controllers | ✅ | |
| D11 | Revenue signal | ⏳ | with advisor |
| D12 | Which distribution the simulated "world" uses | ⏳ | see §6 |
| D13 | Correlation must be kept in the SSH proof (no R = I simplification for the final claim) | ✅ | σ fixed at the start of each rolling-horizon solve |
| D14 | GMM enters SSH as a **joint** 4-dam mixture (F = Σ w_k · Genz_k), not per-dam margins + Gaussian copula | ✅ | copula route fails the convexity condition for our fits; see `docs/ssh_gmm_formulation.tex` |
| D15 | ARCH-X conditions on upstream release level only; no release-ramp covariate | superseded by D19 | release-only R3 test collapsed the DDU-DIU separation; the requested R4 audit restores a fitted ramp term |
| D16 | Promote the native 6 h release-only variance parameters on the revision branch before rerunning results | ✅ integration | Python and MATLAB Tier 1 pass; 48 h Gurobi DIU/DDU smoke passes. The 6 h-fit/hourly-dispatch approximation remains to be assessed before paper-result reruns. |
| D17 | Do not use linear interpolation to create an hourly fitting sample | ✅ | It produces artificial persistence (R² 0.999-1.000), sigma near 1.35 kcfs, and greatly attenuated release dependence. |
| D18 | Apply the native 6 h release-only fit at each hourly simulation step | ✅ | Deliberate approximation chosen to remain close to the manuscript; do not add interpolation or a separate uncertainty clock. |
| D19 | Test a native 6 h release-and-ramp ARCH-X model using the same paper mean and exact travel lags | ✅ integration; MATLAB gate pending | Fit the absolute one-hour upstream release change at the lagged release timestamp. Use the estimated coefficient as-is, with no tuning toward the prior result. New tag: `BPA_HL2_R4_TH0000400`. |

---

## 4. Differences and fixes found along the way

| Item | What was found | Action |
|---|---|---|
| ARCH-X optimiser (real-world) | stopped early in 3 of 8 fits (paper-form JDA, TDA; ridge24 TDA) | fixed in `fitInflowFullYear.py` (scaled parameters, 8 starts); ridge24 TDA γ/σ̄² 1.25 → 1.36, cov95 unchanged |
| TDA travel time | paper said 3 h, code 2 h | paper corrected to 2 |
| Eq. (3) for τ | literal argmax over h ≥ 0 gives 0/0/1 h; notebook restricted h to 5–20 mph river speeds | state the plausible-speed window in the paper |
| Sample size "70,080" | refers to the simulation chain; real-world fit trains on ≈ 43,600 h | clarify which fit the sentence describes |
| Log-normal fit | scipy's 3-parameter fit can run into a degenerate optimum (spike at the smallest residual) | replaced by profile likelihood with mirroring for left-skewed data |
| Coverage | ARCH-X and constant σ give similar cov95; all models under-cover (cov95 0.92–0.95, cov99 0.96) | DDU evidence rests on likelihood-ratio tests and Fig. 1, not cov95 |
| Simulation world shocks | `conditioned_shocks.mat` is **not** Gaussian (excess kurtosis 2.3–3.9 at JDA/TDA/BON, 32 at MCN) | ⚠️ provenance undocumented; scenario bank (HDF5) still to be checked in MATLAB |
| Simulation AR(1) | stored per-year coefficients are close to, but not exactly, leave-one-year-out fits | cannot regenerate; does not affect `archx_params.csv` |

---

## 5. How the distributions were tested

**Real-world chain** (`fitting/residualDistributions.ipynb`): raw residuals binned by upstream release (equal-count bins); each distribution fitted on 2018–22 in each bin, scored on 2023–25 with the KS statistic and test log-likelihood. GMM best at TDA, JDA, BON; log-normal ≈ Normal except in skewed low-release bins.

**Both chains, standardised** (`fitting/sshDistributionCheck.ipynb`): z = residual / ARCH-X σ, one distribution per dam.
- Real-world: z from `fullyear_ridge24.csv` (residual / ridge24 ARCH-X σ).
- Simulation: z rebuilt from `inputs.mat` exactly as the controller sees it — local inflow minus the stored AR(1) forecast, divided by the σ from `archx_params.csv`; train = water years 2018–22, test = 2023–25. Caveat: `archx_params.csv` was fitted on all 8 years, so the simulation "test" is not out of sample for σ.
- World: moments and tail quantiles of `conditioned_shocks.mat`.

| | Excess kurtosis of z (JDA / TDA / BON) | GMM2 gain over Normal, test log-lik / h | Multiplier at ε = 0.05 (per tail ε/8) |
|---|---|---|---|
| Real-world chain | 4.1 / 4.9 / 8.8 | +0.10 / +0.12 / +0.36 | GMM2: ±3.0 to ±3.8 |
| Simulation chain | 0.5 / 0.0 / 0.2 | ≈ 0 | GMM2: ±2.4 to ±2.7 |
| Simulation world (shocks 2024) | 2.7 / 3.9 / 2.3 | — | empirical: ±2.8 to ±3.1 |
| Gaussian | 0 | 0 | ±2.50 |

Reading: real data are heavy-tailed even after ARCH-X; the simulation's large γ absorbs most of that, so the simulation chain's own residuals look nearly Gaussian; the world the controller is scored in sits in between and is clearly heavier-tailed than Gaussian (|z| > 2.50 in 2.2–3.5% of hours vs 1.25% nominal).

**SSH condition (M4):** with R = I, Theorem 1 needs each dam's interval probability ln P_i(a,b) to be concave on {P_i ≥ 1−ε}. Mixture densities are not log-concave, but the condition holds numerically for Normal, log-normal, GMM2 and GMM3 at every dam in both chains for ε ≤ 0.25 (the paper's range).

---

## 6. Simulation strategy — options (D12)

| | **A. Existing world, new controllers** *(preferred)* | **B. Transform the world** | **C. Full rerun** |
|---|---|---|---|
| World | unchanged (`conditioned_shocks`, scenario bank) | z_new = G⁻¹(Φ(z_old)) for the chosen G | regenerate everything, possibly unified chain + R |
| Controllers | Gaussian (published) + log-normal + GMM2, margins from the real-world fit | same three | same three |
| Reruns | only the new controllers, at the benchmark settings (θ = 400, ε grid) | all three controllers | everything |
| Story | "GMM fits real data best; in a heavy-tailed test world, Gaussian under-covers and GMM restores nominal reliability at a cost of …" | cleaner truth-vs-assumption design (as in Qi et al. 2023, §V-D) | most consistent, most work |
| Risk | world provenance must be documented; requires the bank to be heavy-tailed too | needs z_old to be standard Normal, which `conditioned_shocks` is not | time |

Why A is not a "no difference" result: the existing world's tail quantiles (±2.8–3.1) are wider than the Gaussian multiplier (2.50) and narrower than the real-world GMM2 multiplier (3.0–3.8), so the controllers should separate visibly, the Gaussian under-protecting and the GMM somewhat over-protecting. If the controllers were instead fitted to the simulation chain (nearly Gaussian at JDA/TDA/BON), they would barely differ.

---

## 7. Open items and next steps

1. ⏳ D11 revenue signal (advisor).
2. ⏳ D12 world choice; check scenario bank kurtosis in MATLAB:
   `B = load('data/scenario_bank_WY2024_N10_seed20260920_T8760.mat'); kurtosis(B.bank.zseq(:,:,1)) - 3`
3. ⚠️ Document how `conditioned_shocks.mat` and the scenario bank were generated (code not in either repo).
4. Implement in MATLAB (after D12): Bonferroni multipliers q⁻, q⁺ per dam from the chosen distribution; SSH probability F = Π [G(b) − G(a)] with its closed-form gradient; Normal + R = I as a bit-for-bit regression test.
5. Write-up: reply to 2.1(a) using §5; reply to 2.1(b) using `docs/ssh_gmm_formulation.pdf` (proven: Gaussian any R; unimodal R = I; Bonferroni any R. Correlated GMM: convexity not guaranteed → numerical verification, §4.4 of that note).
6. ⏳ Fit the joint 4-dam GMM (K = 2) and run the convexity verification protocol (needs scipy multivariate Normal CDF).

## 8. File map

| File | Role |
|---|---|
| `fitting/fitInflow.py` | sole maintained inflow fitter; writes active ARCH-X parameters and compact validation artifacts |
| `fitting/individualDistributions.ipynb` | individual residual-distribution analysis |
| `fitting/jointDistributions.ipynb` | joint residual-distribution analysis |
| `data/archx_params.csv` | active release-and-ramp ARCH-X parameters |
| `data/inputs.mat` | existing hourly simulation inputs; unchanged in this fitting step |
| `data/conditioned_shocks.mat`, `data/scenario_bank_*.mat` | simulation world |
| `docs/ssh_gmm_formulation.tex/.pdf` | what is proven for SSH under non-Gaussian errors; explicit joint-GMM SSH formulation |
