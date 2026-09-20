# Contributor instructions

Geometric Telemetry Engine (GTE) is the domain-owned geometry operation provider for the Computational
Instrumentation Workbench (CIW). Extend the existing substrate; do not create a
second workbench, identity system, state-estimation authority or execution policy.

## Working contract

- Read `docs/CONTRACT.md`, `docs/STACK_INTEGRATION.md` and
  `docs/CLAUDE_HANDOFF.md` before changing the operation boundary.
- Preserve `gte.project-circle.v1` and its versioned request/result semantics.
  Coordinate incompatible changes with the CIW adapter and its runtime pin;
  introduce a new schema/operation version where required.
- Keep numerical code in GTE. CIW binds, executes, retains and represents the
  operation; do not copy this implementation into the workbench.
- Treat the stack as compatible capability composition, not a mandatory linear
  pipeline. Geometry is scientific input; rendering is a representation. Future
  `State`/`Estimate`/`Telemetry`/`Geometry` types extend existing CIW contracts only
  for concrete integrations; do not add a parallel universal schema.
- Preserve the historical README in `docs/ORIGINAL_DESIGN.md` unchanged. It is
  design history, not a declaration of executable capabilities. The C++ backend
  remains a future implementation behind the same scientific contract.
- Keep the existing invariant corpus. Its citation is not a proof receipt and
  does not establish a working CSE integration.

## Scientific invariants

- Retain original observations, full joint input covariance, pre-projection
  residuals, candidate points, correction diagnostics and declared constraints.
  Never replace evidence with projected values or hide the original discrepancy.
- V1 accepts declared observations. Preserve `source_id` and observation IDs;
  future estimate-consuming inputs must retain source kind and original
  result/evidence references instead of relabeling estimates as observations.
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

## Boundaries and validation

- GTE does not authorize control actions, commit canonical physical state,
  calibrate sensors, solve RTK/GNSS, or certify Lyapunov stability.
- Keep evidence, operation, execution, result and verification identities
  separate. CIW owns these identities and persistence for the integrated path;
  numerical self-checks do not create verification identities.
- General sensitivity tools belong behind the JSPT boundary; physical estimators
  remain domain-owned; PLSR evaluates declared stability models/certificates;
  CSE dispositions remain separate decisions.
- For scientific changes, run the focused numerical tests and the repository
  suite. For boundary changes, also exercise actual CIW create, inspect and replay
  paths with the verified runtime pin. Include refusal and held-candidate cases.
- Use analytic fixtures, finite-difference Jacobian checks, covariance correlation
  checks and relevant metamorphic properties. Add Monte Carlo comparison only
  with a declared distribution, seed, sample count and approximation domain.
- Report observed test results and unrun checks accurately. Standalone operation,
  workbench integration, physical qualification and production readiness are
  distinct claims.
- Do not overwrite another contributor's work or force-push shared history.
  Preserve existing validated behavior while adding the next bounded increment.
