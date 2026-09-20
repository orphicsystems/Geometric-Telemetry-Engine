# Contributing

Preserve `gte.project-circle.v1` and its versioned request/result semantics.
Read [the operation contract](docs/CONTRACT.md) and
[the integration boundary](docs/STACK_INTEGRATION.md). Incompatible boundary
changes require an explicit version and coordinated CIW runtime binding.
Numerical computation remains in GTE; CIW owns execution and retained records.

## Scientific invariants

- Retain original observations, full joint input covariance, pre-projection
  residuals, candidate points, correction diagnostics and declared constraints.
  Never replace evidence with projected values or hide the original discrepancy.
- V1 accepts declared observations. Preserve `source_id` and observation IDs;
  do not relabel a derived estimate as an original observation.
- Declare metric, frame, coordinate order, units, acquisition time and constraint
  validity. No silent frame/unit conversion, resampling, winding inference or
  physical dynamics.
- The initial circle has fixed exact geometry. Refuse unsupported uncertain
  geometry; do not silently substitute zero uncertainty for missing information.
- Preserve cross-sample covariance blocks. Primary manifold uncertainty is joint
  tangent covariance, with tangent bases and reference points. Ambient projected
  covariance is a rank-deficient diagnostic, not a full-rank posterior.
- Label Jacobian propagation as first order, conditional on the declared model.
  A smaller displayed covariance or a zero post-projection residual is not
  evidence of improved physical accuracy.
- Evaluate the half-open validity interval at acquisition. Replaying a historical
  request must not change its scientific outcome because wall-clock time passed.
- Preserve the distinction between invalid-input refusal, a numerically computed
  candidate held by policy, and eligibility under the declared policy. Neither a
  successful transport response nor eligibility implies verification.
- Retain antipodal ambiguity in shortest-arc diagnostics. Never manufacture a
  unique signed arc, trajectory, velocity or winding count from insufficient data.
- Reject malformed/nonfinite data and unsupported declarations. Bound batch size
  and numerical computation; do not repair covariance by silently discarding
  correlations or clipping negative eigenvalues.

## Validation and repository boundaries

- Keep evidence, operation, execution, result and verification identities separate.
- Numerical self-checks do not establish physical qualification or authorization.
- Preserve the invariant corpus; a citation is not a proof receipt.
- Run focused numerical tests and the repository suite for scientific changes.
  For operation-boundary changes, exercise CIW creation, inspection and replay
  with the required runtime revision, including refusals and held candidates.
- Use declared analytic fixtures, finite-difference checks, covariance correlation
  checks and relevant metamorphic properties. Monte Carlo comparisons require a
  declared distribution, seed, sample count and approximation domain.
- Report observed results and unrun checks accurately. Preserve concurrent work
  and existing validated behavior; do not force-push shared history.
