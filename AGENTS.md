# Repository working rule

- Manuscript fidelity is the governing priority. Follow the current paper as
  closely as possible when implementation choices are ambiguous.
- Do not propose alternative models, optional experiments, refactors, or
  extra tests unless they are required to verify the paper-aligned path or the
  user explicitly requests them. Prefer the smallest direct next step.
- Keep the inflow fitting workflow in `fitting/fitInflow.py`.
- Extend that file for the selected model; do not create a new fitter, test,
  or validation directory for each experiment without explicit user approval.
- Put rejected alternatives and their conclusions in
  `docs/revision_progress_report.md`, not in parallel production code.
- Keep generated fitting artifacts limited to `data/archx_params.csv`,
  `validation/inflow_fit_summary.csv`, and `validation/inflow_fit_report.md`.
- Use the native six-hour release-and-ramp coefficients directly in the hourly
  simulator; do not add interpolation or a separate six-hour update clock.
- Release-and-ramp ARCH-X is the sole inflow uncertainty implementation. Do not
  restore the legacy binned ramp-sigma model or a `SigmaModel` switch.
- `single-period/` is legacy and out of scope unless the user explicitly asks.
