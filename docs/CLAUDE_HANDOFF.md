# Claude handoff

Use **Geometric Telemetry Engine (GTE)** as the display name and
**constraint-based geometric reconciliation and uncertainty propagation** as
the technical description. Use the canonical GitHub repository
`giasonpooni/Geometric-Telemetry-Engine` and retain existing package/module names
and operation IDs for compatibility. The current executable role is a
geometric reconciliation operation provider; geodesic flow, sensor fusion and
dynamical state reconstruction remain separately scoped future capabilities.

## Starting point

The previously archived repository contained an architectural sketch and an
invariant-corpus citation. The sketch is preserved byte-for-byte in
[`ORIGINAL_DESIGN.md`](ORIGINAL_DESIGN.md). It described a C++ engine with
manifolds, geodesic dynamics and Lyapunov filtering; it was not an implemented or
validated runtime.

The repository now carries two bounded Python/NumPy reference operations and the
existing CIW integration seam. It extends the instrumentation stack instead
of creating a separate state-estimation or verification system. Read
[`CONTRACT.md`](CONTRACT.md), [`STACK_INTEGRATION.md`](STACK_INTEGRATION.md) and
[`../AGENTS.md`](../AGENTS.md) first.

The intended direction is composable scientific instrumentation for physical
systems with geometry: geometric, spectral, estimation, sensitivity and dynamics
providers operating on compatible scientific records with shared frame, time,
units, covariance and provenance conventions. Geometry participates in the
computation; rendering exposes retained results. Treat the conceptual stack as
a composition graph, not a requirement that every investigation pass through
every tool in a fixed order. Keep repositories and domain responsibilities
separate.

### Phase 1 — Delivered foundation

- `gte.project-circle.v1`: explicit two-dimensional circle projection with a
  declared Euclidean metric, frame, metre units and acquisition-time validity.
- Full joint observation covariance, analytic Jacobians, intrinsic tangent joint
  covariance and separately labeled ambient covariance diagnostics.
- Raw observations, pre/post residuals and correction vectors retained together.
  Policy limits can hold the whole candidate batch without erasing diagnostics.
- Shortest signed circle arcs between projected samples, retaining antipodal
  ambiguity. No physical geodesic motion or winding count is inferred.
- A bounded JSON subprocess interface for a pinned CIW runtime. CIW owns the
  investigation and separate evidence/operation/execution/result/verification
  identities; GTE owns numerical computation.
- A synthetic reference fixture and validation of the declared computation.

The current source contract is declared observations, with `source_id` and
ordered observation IDs returned. An upstream estimate does not yet have a
typed source-kind/result-reference input here; do not relabel one as a raw
observation to imply that integration is complete.

The foundation does not provide sensor calibration, physical qualification,
GNSS/RTK processing, a dynamical state estimator, a stability proof, a real-time
loop, a C++ backend or a GTE-specific Godot viewport.

### Phase 2 — Delivered uncertain geometry

- `gte.project-circle.v2` with `gte.circle-request.v2` and
  `gte.circle-result.v2`. v1 is untouched and still refuses uncertain geometry;
  v2 refuses the `fixed_exact` string. The adapter dispatches on operation ID,
  the CLI on the declared request schema, and neither upgrades a request.
- Geometry declared as a joint Gaussian over `[center_x, center_y, radius]` in
  metres, with its own recorded source and a required `2N x 3`
  observation/geometry cross block. An exactly zero cross block is the explicit
  independence declaration; omitting it is a refusal. The assembled
  `(2N+3) x (2N+3)` matrix is what gets admitted, so two individually valid
  blocks joined by an impossible correlation are refused rather than rescaled.
- `estimation_basis` separates `declared_exact_synthetic` from
  `empirical_estimate` and is refused when it disagrees with the numbers
  supplied, so a deliberately exact synthetic circle cannot be presented as an
  estimate of a physical one.
- Analytic joint Jacobian `dp/dx = J`, `dp/dc = I - J`, `dp/dR = u`, checked
  against central differences in every block. The three geometry columns are
  shared by all samples, so the geometry term has rank at most three for any
  batch size; a test holds the batch-mean variance constant from four to
  sixty-four samples while independent noise falls as `1/N`.
- Radial, tangent, tangent-radial cross, adjacent-arc and pre-projection
  residual covariances, each also split into observation, geometry and cross
  terms that sum back to the total. Radial candidate uncertainty is entirely
  geometry-borne: under v1 it is identically zero, and the reported
  `shared_geometry_radial_variance_fraction` on the shipped fixture is `1.0`.
- Conditioning against the *offset* `x_i - c`, whose covariance includes the
  center block and the observation/center cross terms, plus
  `radius_relative_sigma`, `center_relative_sigma`, a `bilinear_ratio` for the
  neglected `dR du` product, and a `max_geometry_relative_sigma` policy limit
  that holds the whole batch like the existing limits.
- `normalized_radial_residual`: the pre-projection residual standardized by the
  sigma the declared joint covariance predicts for it. The post-projection
  residual stays reported and stays zero by construction; it is never used as
  evidence.
- A reproducible constraint experiment,
  [`validation/constraint_experiment.py`](../validation/constraint_experiment.py),
  whose geometry is fitted to a calibration draw disjoint from the held-out
  observations it reconciles, with declared arms for a correct estimate, a
  displaced center and a wrong radius. It exits nonzero if the declared arm
  loses coverage or a wrong constraint goes undetected, and CI runs it.

Phase 2 does **not** deliver the CIW side: the workbench is still bound and
pinned to `gte.project-circle.v1` only, and no v2 request has been created,
inspected or replayed through it. The experiment's reference circle is declared
synthetically; no physical circle was measured. The geometry declaration is a
parameter block with a free-text `reference`, not a typed binding to an upstream
result or evidence identity.

### Validation record

Phase 1 validation was performed on 2026-09-20 with Python 3.12.14, NumPy 2.4.3
and pytest 9.0.2: 81 tests passed, finite-difference and analytic Jacobians
agreed, a seeded 120,000-sample Monte Carlo matched the tangent covariance,
invalid mixed-scale covariance was rejected, and a CIW child-process create,
inspect and replay run passed for `gte.project-circle.v1`.

Phase 2 validation was performed on 2026-09-20 with Python 3.11.15, NumPy 2.4.6
and pytest 9.1.1:

| Check | Observed outcome |
| --- | --- |
| `python -m pytest -q` | 149 passed in 9.3 s; the 81 Phase 1 tests are unchanged |
| `python -m geodesic_telemetry project examples/circle.json` and `examples/circle-uncertain.json` | Both executed standalone and selected their declared operation |
| Joint Jacobian against central differences | Agreement to `3e-9` in every observation and geometry block, including the arc and residual rows |
| v2 with an exactly zero geometry declaration | Reproduces the v1 tangent and ambient covariances to `1e-24` and the v1 projected points and arcs exactly |
| Seeded 200,000-sample Monte Carlo over all `2N+3` parameters | Tangent, radial, tangent-radial cross and arc covariances within 2% relative Frobenius error at a linearization ratio of `9.3e-4` |
| The same construction outside the declared domain | At a linearization ratio of `1.05`, the first-order radial covariance is wrong by 40%; a test asserts the failure so the claimed domain cannot be widened silently |
| Shared-geometry persistence | Batch-mean radial variance from a declared radius is exactly `sigma_R^2` at both 4 and 64 samples, while independent observation noise falls by the expected factor of 16 |
| Constraint experiment, 600 trials, seed 20260302 | Declared arm: tangential coverage 0.935, radial 0.937, both inside the accepted interval `[0.9271, 0.9729]`, RMS standardized error 1.03 and 1.00, pre-projection residual RMS z 1.00 |
| Same experiment, deliberately wrong constraints | Displaced center (3 mm): radial coverage 0.042, RMS z 17.0. Wrong radius (2 mm): radial coverage 0.000, RMS z 14.7. Both kept tangential coverage near 0.94, and neither was held by policy |
| Jointly impossible covariance blocks | Refused with `input_covariance` although each block is separately valid |
| `estimation_basis` disagreeing with the declared numbers | Refused with `geometry_uncertainty_inconsistent` in both directions |
| CIW create, inspect and replay for `gte.project-circle.v2` | **Not run.** No workbench binding or runtime pin exists for v2 |
| Any physically acquired circle | **Not run.** Every fixture and reference circle in this repository is synthetic |

The source revision is pinned by CIW's `src/ciw/adapter-runtimes.json`; that file
is the authoritative paired runtime binding. The companion integration guide is
[CIW `docs/GTE.md`](https://github.com/giasonpooni/Computational-Instrumentation-Workbench/blob/main/docs/GTE.md).
GTE was revived from `0687fc19e44239834dbc580f3c8367689399896e`; the workbench
integration started from `54ed08eafb4297cd34a348fa84a219d31d93ae96` and preserves
subsequent upstream changes if present at publication.

Independent review also tightened covariance admission, type-sensitive retained
source bindings, captured selection support, role classification and refusal
exit semantics. CIW uses its existing `backend` operation role and an
`operation_provider` manifest; no estimator qualification is inferred. Explicit
constraint/policy overrides retain the original observations and record new
execution parameters. The complete retained batch must lie inside the captured
analysis interval; partial-batch selection is refused in this version.

No physical trace, sensor calibration, GNSS dataset, C++ backend, platform timing
qualification or GTE viewport was exercised. CI config declares additional
Python/platform jobs; local testing alone does not establish their remote result.

## Next work

### Phase 2 remainder — workbench binding and a measured constraint

The numerical work of Phase 2 is done. Two pieces of it are not, and both need
something outside this repository.

1. **Bind v2 in CIW.** Add `gte.project-circle.v2` to CIW's
   `operation_provider` manifest under its existing `backend` operation role;
   no estimator qualification is implied and no new role is needed. Extend the
   adapter path to carry the v2 operation ID and the `gte.circle-request.v2`
   object unchanged, then update `src/ciw/adapter-runtimes.json` to the GTE
   commit that contains v2. Create, inspect and replay one v2 investigation,
   and confirm every retained v1 request still replays to the same result under
   the new pin. Record the outcome in CIW's `docs/GTE.md`. The result is larger
   than a v1 result and its arc covariance contains `null` entries at antipodal
   pairs; check that CIW retains and re-serializes both without repair.
2. **Measure a constraint.** Everything in this repository's experiment is
   synthetic, including the reference circle. Choose a circle whose geometry can
   be independently measured, and record radius and center, acquisition time,
   measurement conditions, the instrument and its uncertainty, and the
   independent reference separately from the fitted estimate. Keep the existing
   experiment structure: the geometry estimate must come from a calibration
   acquisition disjoint from the reconciled batch, and the wrong-center and
   wrong-radius arms must stay, because an experiment that cannot detect a wrong
   constraint has not tested anything. Expect the declared coverage to be harder
   to achieve than it is synthetically; report where it fails rather than
   loosening the acceptance criteria.

Do not extend the numerical surface further before those two are done. In
particular, do not add a third schema version to carry a physical measurement
that the v2 contract already represents.

If the next selected use case consumes an upstream estimate or geometry
artifact, add explicit source kind and original result/evidence references at
that boundary. The v2 `geometry_uncertainty.reference` field is free text and is
deliberately not such a binding. Conceptual `State`, `Estimate`, `Telemetry` and
`Geometry` types must specialize the existing CIW contracts only where an actual
composition requires it. Preserve coordinate frames, units, time and covariance
semantics; do not introduce a second universal record or identity system.

If availability/freshness becomes necessary, distinguish acquisition validity,
knowledge availability and evaluation `as_of`. Retain all required timestamps
and evaluate deterministic rules against the recorded `as_of`; do not let
current wall-clock time change an old replay. A geometry estimate has its own
knowledge time, which the current contract does not represent: v1 and v2 both
implement acquisition validity only.

Acceptance evidence for the remainder: a v2 investigation created, inspected and
replayed through CIW under an updated pin; unchanged replay of every retained v1
request; and one constraint experiment whose reference is measured rather than
declared, reported with its instrument uncertainty and the same two-sided
acceptance criteria and wrong-constraint arms used here.

### Phase 3 — One real trace and domain model

Select one physical use case before adding another manifold. A rotary bench or
known circular mechanism is a direct continuation; a GNSS trace requires a
different domain contract. Record acquisition and calibration upstream, retain
the exact original trace and coordinate metadata, and compare unprojected
observations, candidate points and the independent reference on held-out trials.

Separate model mismatch, measurement error, missing data and numerical failure.
Introduce a physical state estimator only when a declared observation/dynamics
model is available. Keep that provider distinct from geometric projection.

Acceptance evidence: a complete trace-to-investigation path, identified
reference uncertainty, held-out comparison, failures induced by a wrong
constraint, honest uncertainty assessment and offline replay from retained
inputs. Neither a visual match nor a decreasing residual is sufficient.

Covariance describes uncertainty under the declared model; it does not quantify
all epistemic confidence or certify physical correctness. When evaluating
coverage or consistency, declare the reference uncertainty, residual type,
sampling/independence basis and two-sided acceptance criteria. A projection's
post-fit residual is not a predictive innovation.

### Phase 4 — Additional manifolds, stability and optional C++

Add one geometry justified by the selected domain. Declare metric, coordinates,
tangent convention, retraction/exp/log behavior, cut-locus handling and covariance
transport before exposing a general manifold API. Reuse geometry/path providers
and JSPT through explicit contracts where useful.

PLSR evaluates declared model/certificate combinations. Integrate its result as
a separate record only for a compatible model; do not enforce an arbitrary
`V(next) <= V(previous)` test and label that a stability proof. CSE retains
separate decision authority.

The original C++ objective remains available as an additional backend. Profile
the executable workload first, choose a measured requirement, and validate any
C++ implementation against the retained reference fixtures and declared numeric
tolerances. Keep one scientific contract and avoid a parallel identity or
persistence system.

## Review checklist for every increment

- Which new capability executes, and which remains a proposal?
- Which inputs, frames, units, time rules and uncertainty assumptions changed?
- Are original observations and failed/held attempts still inspectable?
- Are intrinsic covariance, cross-covariance and shared terms preserved?
- Do operation success, reconciliation status, verification and decision remain
  distinct?
- Do current GTE fixtures and CIW replay still pass with the intended source pin?
- What independent evidence tests the physical claim, if one is being made?

Keep changes focused and reviewable. Update the runnable commands, contract,
tests, CIW pin and catalogue together when the integration boundary changes.
