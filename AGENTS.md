# Contributor instructions

Geometric Telemetry Engine (GTE) is the domain-owned geometry operation provider for the Computational
Instrumentation Workbench (CIW). Extend the existing substrate; do not create a
second workbench, identity system, state-estimation authority or execution policy.

## Working contract

- Read `docs/CONTRACT.md`, `docs/STACK_INTEGRATION.md` and
  `docs/CLAUDE_HANDOFF.md` before changing the operation boundary.
- Preserve `gte.project-circle.v1` and `gte.project-circle.v2` and their
  versioned request/result semantics. Neither version reinterprets the other's
  declarations. Coordinate incompatible changes with the CIW adapter and its
  runtime pin; introduce a new schema/operation version where required.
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
- v1 geometry is fixed and exact; it refuses an uncertain declaration. v2 accepts
  a declared joint Gaussian over `[center_x, center_y, radius]` and refuses the
  v1 string. Never silently substitute zero uncertainty for missing information:
  the observation/geometry cross block is required, and an exactly zero matrix is
  an explicit independence declaration, not an omission.
- Admit the *assembled* joint covariance, not the blocks one at a time. Two
  individually valid blocks joined by an impossible correlation must be refused.
- Keep `estimation_basis` honest. A deliberately exact synthetic circle and an
  empirically estimated physical one are different claims, and a declaration that
  disagrees with the numbers supplied is refused.
- Declared geometry is shared by every sample. Retain the observation, geometry
  and cross terms of each propagated covariance; the geometry term has rank at
  most three for any batch size and must never be treated as noise that averages
  away. Radial candidate uncertainty exists only because geometry is uncertain.
- A post-projection residual is zero by construction and can never test the
  model. Use the pre-projection residual standardized by its predicted sigma,
  and an independent reference, to assess a physical claim. Report where the
  first-order approximation fails rather than widening its claimed domain.
- Preserve cross-sample covariance blocks. Primary manifold uncertainty is joint
  tangent covariance, with tangent bases and reference points. Ambient projected
  covariance is a diagnostic, not a posterior: it is rank deficient under exact
  geometry, and its extra rank under v2 comes from the declared geometry rather
  than from added evidence.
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
- A reference comparison must declare its reference uncertainty, residual type,
  sampling/independence basis and two-sided acceptance criteria, and must include
  an arm with a deliberately wrong constraint. An experiment that cannot detect a
  wrong constraint has not tested anything.
- Report observed test results and unrun checks accurately. Standalone operation,
  workbench integration, physical qualification and production readiness are
  distinct claims.
- Do not overwrite another contributor's work or force-push shared history.
  Preserve existing validated behavior while adding the next bounded increment.
