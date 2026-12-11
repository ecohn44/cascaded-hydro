# Comment 2.3b handoff: bisection line search

## Objective

Address Reviewer 2.3b with a short, rigorous justification that Step 2a can find a boundary parameter by bisection. Keep all future discussion concise and explain one idea at a time.

## Sources

- Manuscript: `/Users/elizacohn/Desktop/Real_time_Coordination_of_Cascaded_Hydroelectric_Generation_under_Decision_Dependent_Uncertainties__IEEE_Trans_ (27).pdf`
- Reference: `/Users/elizacohn/Desktop/Revisions II References/chp11Prekopa-Stochastic-Programming.pdf`
- Relevant reference passage: Prékopa, Section 11.5, especially equation (11.5.4) and the bisection discussion on pp. 338--339.
- The Prékopa book is reference [56] in the manuscript. Confirm the BibTeX key before inserting `\cite[Sec.~11.5]{...}`.

## Direct notation mapping

Prékopa defines

\[
x_\lambda=x_{\mathrm{out}}+\lambda(x_{\mathrm{in}}-x_{\mathrm{out}}),
\qquad
P(Tx_\lambda\geq\xi)=p.
\]

The manuscript uses the same construction:

\[
\mathbf{x}^{(k,*)}_t
=(1-\lambda)\mathbf{x}^{(k)}_t
+\lambda\mathbf{x}^{\mathrm{sl}}_t,
\qquad
\phi(\mathbf{x}^{(k,*)}_t)=1-\varepsilon.
\]

Mapping:

- `x_out` = current infeasible point `\mathbf{x}^{(k)}_t`
- `x_in` = strictly feasible Slater point `\mathbf{x}^{\mathrm{sl}}_t`
- `p` = `1-\varepsilon`
- `P(Tx\geq\xi)` = the manuscript probability `\phi(\mathbf{x}_t)`
- `T` = Prékopa's deterministic matrix mapping decisions to the random-constraint thresholds. The manuscript instead has affine lower and upper inflow bounds.

## Proof logic agreed upon

Let

\[
h_t(\mathbf{x}_t)=\phi(\mathbf{x}_t)-(1-\varepsilon).
\]

Assume

\[
h_t(\mathbf{x}^{(k)}_t)<0,
\qquad
h_t(\mathbf{x}^{\mathrm{sl}}_t)>0.
\]

Following Prékopa, define the largest feasible step from the inner point toward the outer point:

\[
\bar\lambda=
\max\left\{
\lambda\in[0,1]:
h_t\!\left(
\mathbf{x}^{\mathrm{sl}}_t
+\lambda(\mathbf{x}^{(k)}_t-\mathbf{x}^{\mathrm{sl}}_t)
\right)\geq0
\right\}.
\]

The set is nonempty and closed because it contains `0` and `h_t` is continuous, so the maximum exists. Since the outer point is infeasible, `\bar\lambda<1`. Continuity forces the constraint to be active at `\bar\lambda`; otherwise the step could be increased. Under the manuscript's parameterization, `\lambda^\star=1-\bar\lambda`.

Bisection converges to this boundary parameter. Continuity implies that, for every probability tolerance `\delta>0`, a finite bisection iterate satisfies

\[
1-\varepsilon
\leq \phi(\mathbf{x}^{(k,*)}_t)
\leq 1-\varepsilon+\delta.
\]

Important distinction: exact equality is the limiting boundary point; finite bisection is guaranteed for the manuscript's nonzero tolerance.

## Preferred concise LaTeX proof

```latex
\begin{proof}
\rev{Define $h_t(\mathbf{x}_t)=\phi(\mathbf{x}_t)-(1-\varepsilon)$.
Since $\phi$ is continuous and log-concave, $h_t$ is continuous and
quasi-concave. Following \cite[Sec.~11.5]{Prekopa1995}, let}
\[
\rev{
\bar{\lambda}
=
\max\left\{
\lambda\in[0,1]:
h_t\!\left(
\mathbf{x}^{\mathrm{sl}}_t
+\lambda(\mathbf{x}^{(k)}_t-\mathbf{x}^{\mathrm{sl}}_t)
\right)\geq0
\right\}.
}
\]
\rev{This maximum exists because the set is nonempty and closed.
Moreover, $\bar{\lambda}<1$ because $\mathbf{x}^{(k)}_t$ is
infeasible. Continuity implies that the constraint is active at
$\bar{\lambda}$; otherwise, $\bar{\lambda}$ could be increased.
Therefore, with $\lambda^\star=1-\bar{\lambda}$,}
\[
\rev{
\phi\!\left(
(1-\lambda^\star)\mathbf{x}^{(k)}_t
+\lambda^\star\mathbf{x}^{\mathrm{sl}}_t
\right)
=1-\varepsilon.
}
\]
\rev{Bisection converges to $\lambda^\star$ and, by continuity,
reaches the prescribed probability tolerance after finitely many
iterations.}
\end{proof}
```

Replace `Prekopa1995` with the manuscript's actual bibliography key.

## Next step

Continue reading Section 11.5 line by line, beginning immediately after equation (11.5.4): the lower and upper probability bounds and the definitions of `\lambda_{\mathrm{lo}}` and `\lambda_{\mathrm{up}}`.
