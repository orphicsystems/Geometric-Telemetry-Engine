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

The current increment establishes a bounded Python/NumPy reference operation and
the existing CIW integration seam. It extends the instrumentation stack instead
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

### Validation record

Validation performed on 2026-09-20 with Python 3.12.14, NumPy 2.4.3 and
pytest 9.0.2:

| Check | Observed outcome |
| --- | --- |
| `python -m pytest -q` | 81 passed, including 38 geometry tests |
| `pip install --no-deps --no-build-isolation -e .` and installed `gte project examples/circle.json` | Successful package installation and standalone execution |
| Finite-difference and analytic Jacobians | Agreement within declared test tolerances |
| Seeded 120,000-sample small-noise Monte Carlo | Agreement with local tangent covariance within the declared comparison tolerance |
| Invalid mixed-scale covariance | Rejected, including negative small variances concealed by a large independent block in the initial implementation |
| Raw input, policy holds, stale constraint, malformed JSON, singularity and antipodal ambiguity | Covered by operation tests |
| CIW real child-process creation, inspection and replay | Initial 20-test integrated run passed; final companion pin/gate are recorded in CIW's GTE guide |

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

### Phase 2 — Constraint validity and uncertain geometry

Start with a concrete experiment before adding general abstractions. Choose a
circle fixture whose geometry can be independently measured. Record radius and
center, acquisition time, measurement conditions, uncertainty source and an
independent reference. Distinguish a deliberately exact synthetic declaration
from an empirically estimated physical constraint.

Build and test the following bounded changes:

1. Version the request/result contract to represent uncertain geometry with
   parameter order `[center_x, center_y, radius]`, units and an explicitly
   declared joint covariance over observations and geometry. Do not retrofit
   uncertainty into the v1 `fixed_exact` declaration.
2. Derive and independently check the joint Jacobian. Include all cross terms;
   the shared geometry contribution must remain correlated across samples and
   must not average away as independent measurement noise.
3. Retain numerical conditioning and approximation-domain checks. Compare
   Jacobian propagation against a seeded Monte Carlo experiment within the
   declared small-noise regime and outside it. Report where the approximation
   fails rather than silently broadening its claimed validity.
4. Establish tests for wrong center/radius, changed geometry, excessive
   corrections and validity boundaries. Use independent physical reference
   errors to assess correctness; post-projection residual zero is guaranteed by
   construction and cannot validate the model.
5. Extend CIW through its existing operation/result boundary, update its pin,
   and replay retained requests. Preserve existing v1 fixture outcomes.

If the next selected use case consumes an upstream estimate or geometry
artifact, add explicit source kind and original result/evidence references at
that boundary. Conceptual `State`, `Estimate`, `Telemetry` and `Geometry` types
must specialize the existing CIW contracts only where an actual composition
requires it. Preserve coordinate frames, units, time and covariance semantics;
do not introduce a second universal record or identity system.

If availability/freshness becomes necessary, distinguish acquisition validity,
knowledge availability and evaluation `as_of`. Retain all required timestamps
and evaluate deterministic rules against the recorded `as_of`; do not let
current wall-clock time change an old replay. The current v1 contract implements
acquisition validity only.

Acceptance evidence: analytic and finite-difference agreement, retained joint
correlation, declared Monte Carlo comparison, wrong-geometry cases, unchanged v1
replay and one reproducible independently referenced constraint experiment.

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
