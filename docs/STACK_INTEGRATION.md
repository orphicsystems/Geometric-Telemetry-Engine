# Geometric Telemetry Engine in the instrumentation stack

**Technical role:** an experimental geometric reconciliation operation provider.
**Description:** constraint-based geometric reconciliation and uncertainty
propagation. GTE is the acronym for the current display name. The canonical
repository is `giasonpooni/Geometric-Telemetry-Engine`; historical package and
operation identifiers remain unchanged. Geodesic diagnostics are one geometry
capability within this scope.

GTE provides geometry operations behind the existing CIW adapter seam. Its first
operation, `gte.project-circle.v1`, produces a geometric reconciliation candidate
and uncertainty diagnostics for a declared exact circle. `gte.project-circle.v2`
adds the case where the circle is itself an estimate carrying a declared joint
covariance over `[center_x, center_y, radius]`. Neither replaces the workbench,
measurement chain, physical estimator or decision layer.

The architectural direction is **composable scientific instrumentation for
physical systems with geometry**: observations, geometry and state estimates can
be interrogated by geometric, spectral, statistical and dynamical operators
while retaining frames, time, units, covariance and provenance. Geometry is a
computational input with a declared metric and model; its display is a separate
representation. The reference circle establishes one executable part of that
direction, not a complete spatial state-estimation runtime.

## Composition and shared records

The stack is a capability composition graph, not a mandatory linear pipeline.
Geometry can constrain an estimator, or an estimator can produce states for a
geometric diagnostic. Spectral analysis may consume the original telemetry or a
declared derived sequence. Calibration and uncertainty travel with evidence
throughout; they are not a late stage attached after the computation. Each
composition requires compatible inputs, assumptions and output semantics.

Use the existing CIW record, manifest, operation and identity contracts as the
substrate. Preserve the separate repositories and domain ownership. Future
conceptual types such as `Observation`, `State`, `Estimate`, `Telemetry`,
`Geometry`, `CoordinateFrame`, `Transform`, `Trajectory`, `Covariance`,
`Diagnostic` and `Evidence` should specialize or reference those contracts when
a concrete integration needs them. They are not permission to invent a parallel
universal schema or silently flatten distinct kinds of evidence into `State`.

| Compatibility axis | Requirement before composing providers |
| --- | --- |
| Quantity and source kind | Identify observation, estimate or geometric artifact and preserve its upstream reference |
| Frame and units | Match named coordinates/units or apply an explicit retained transform |
| Time | State acquisition/validity semantics and any supported availability or sampling assumptions |
| Geometry | Declare metric, constraints, coordinate chart and validity domain |
| Uncertainty | Retain covariance basis/order, correlations, shared parameters and approximation meaning |
| Provenance | Preserve source evidence and separate operation/execution/result/verification identities |

Both GTE requests accept declared observations, with `source_id` and ordered
observation IDs retained in the result. Neither accepts a typed upstream estimate
or geometry-artifact reference. The v2 geometry declaration is a plain parameter
block with a free-text `reference`, not a binding to an upstream result: it
records that a geometry estimate exists and what its covariance is, and does not
link it to the evidence or result identity it came from. Supplying that link is
the boundary work for the first composition that actually consumes an upstream
estimate, and it must preserve source kind and result/evidence binding
explicitly instead of relabeling an estimate as a fresh observation.

Covariance quantifies uncertainty under declared probabilistic and numerical
assumptions. It is not a general measure of epistemic confidence, model
correctness or physical truth. Conditioning and consistency diagnostics can
expose failures of those assumptions; passing them still does not establish a
complete physical model.

## Ownership

| Component | Responsibility | Integration status in this GTE foundation |
| --- | --- | --- |
| GTE | Declared circle projection, joint observation/geometry covariance propagation and shortest-arc diagnostics | Executable Python/NumPy reference operations v1 and v2 |
| CIW | Explicit runtime binding, execution, separate identities, retained records and replay | Additive headless adapter path bound to v1; the v2 operation ID is not yet bound or pinned |
| RCI | Measurement-chain configuration, calibration and calibrated observation evidence | Existing stack boundary; no direct RCI-to-GTE workflow supplied |
| FSRT | Physical model, state estimation, residuals, covariance and domain checks | Existing stack boundary; GTE does not replace its estimates |
| JSPT | General sensitivity/Jacobian/covariance operations and independent comparisons | Future integration; the analytic circle Jacobian remains local in this slice |
| Intrinsic Surface Geodesics / Curved Surface Runtime | Domain-owned path geometry and path sensitivity | Future geometry/provider bindings, not circle-operation dependencies |
| PLSR / GAT | Separately scoped certificate evaluation or verification | Future attachments; GTE numerical checks are not their verdicts |
| CSE | Evidence-to-decision disposition | Future attachment; no canonical-state or control authorization from GTE |
| YWIR / SRA | Admission policy and typed execution-plan compilation | Existing architecture boundaries; no new GTE scheduler or execution authority |
| DAF | Durable history through an identity-preserving adapter | Future persistence binding; CIW currently retains the integrated investigation |

Consult the current CIW documentation and pinned sources for the implemented
status of those other tools. A role in this table does not imply an executable
connection to GTE.

## Executable flow

1. The caller declares observations, their complete joint covariance, acquisition
   coordinates, circle geometry and reconciliation limits.
2. CIW retains the request as evidence and invokes its explicitly bound GTE
   runtime. A saved request cannot choose an executable or authorize execution.
3. GTE validates the declaration, computes the candidate and diagnostics, and
   returns scientific data or an explicit refusal.
4. CIW retains operation, execution and result records with separate identities.
   Read-only inspection uses saved records; explicit replay recomputes through
   the pinned runtime and creates a new execution.
5. Downstream verification and decision systems can later attach independent
   records. Nothing in this flow changes an observation into verified truth.

The current path is a bounded offline batch operation. It does not implement
continuous telemetry acquisition, live resampling, a real-time control loop or a
domain-specific Godot viewport. The JSON subprocess contract is documented in
[`CONTRACT.md`](CONTRACT.md).

## Covariance boundary

For `N` two-dimensional observations, the v1 input matrix is `2N × 2N` in
sample-major `x,y` order. Cross-sample blocks are supplied explicitly and remain
in the computation. The primary output is `N × N` local arc-length tangent
covariance; it has one intrinsic coordinate per projected sample. Each tangent
basis and reference point is retained. The `2N × 2N` ambient covariance is a
separate diagnostic and is generally singular.

v2 extends the declared parameter vector by the three geometry parameters, so
the admitted matrix is `(2N+3) × (2N+3)` assembled from a `2N × 2N` observation
block, a `3 × 3` geometry block and a required `2N × 3` cross block. The
assembled matrix is what must be positive semidefinite; a pair of individually
valid blocks joined by an impossible correlation is refused. An exactly zero
cross block declares independence explicitly instead of assuming it.

The three geometry parameters are shared by every sample, so their contribution
has rank at most three whatever the batch size and does not average away as
independent measurement noise would. v2 therefore reports each propagated
covariance split into observation, geometry and cross terms that sum back to it.
It also reports radial covariance, which is identically zero under v1: a
candidate lies on the declared circle by construction, so it acquires radial
uncertainty only when the circle itself is uncertain. For the same reason the
ambient covariance stops being rank deficient.

All of these matrices describe first-order propagation through a deterministic
function conditional on the declared model. They do not add evidence, estimate a
physical process covariance or establish a calibrated posterior. Projection can
increase some uncertainties, particularly when observations lie inside the
circle. Neither a smaller covariance nor enforced circle satisfaction proves the
circle is the correct model. A declared geometry covariance is a statement about
the constraint, not a measurement of it; `estimation_basis` records whether it
was declared exactly or estimated, and the operation refuses a declaration that
disagrees with the numbers supplied.

For a future estimate-consuming operation, an estimate imported from FSRT or
another provider must retain its source kind, original result/evidence binding
and covariance semantics. A GTE candidate would be a derived result linked to
that estimate; it must not overwrite it. Correlations shared with geometry,
calibration or other observations must be represented or explicitly excluded by
a justified declaration before extending the model.

## Status boundary

| Outcome | Meaning | Permitted interpretation |
| --- | --- | --- |
| Refused | The declaration or domain is unsupported/invalid, or numerical evaluation cannot be completed | No accepted geometric result |
| Candidate held | Candidate and diagnostics computed; at least one declared reconciliation limit failed | Retain candidate for inspection; reconciled points are absent |
| Candidate eligible | Candidate satisfies the declared correction and linearization limits | Eligible under those limits only |
| Numerical self-check passed | Circle/covariance numerical checks succeeded | A computational diagnostic, not external verification |

The engine's `eligible` label is distinct from execution admission, physical
validation, certificate verification and operational authorization. CSE or any
other decision provider must issue its own disposition rather than inheriting
authorization from this label.

## Extension path

1. **Executable foundation.** Circle operation, full joint covariance, explicit
   refusals/held candidates and retained headless CIW investigations. This is the
   implemented scope of the current increment.
2. **Constraint validity and uncertain geometry.** Uncertain center/radius
   through `gte.project-circle.v2`, with a joint observation/geometry covariance,
   required cross terms, declared parameter ordering and retained shared
   uncertainty, on a versioned schema that leaves `fixed_exact` semantics alone.
   Implemented here, together with a reproducible reference experiment whose
   geometry is estimated from a disjoint calibration draw. The independently
   *measured* constraint bench is not implemented; the experiment's reference
   circle is synthetic. The CIW adapter binding and runtime pin for v2 are
   separate work in that repository.
3. **Real trace and domain extension.** Select one measurable physical system,
   document its acquisition/calibration and frames, and retain a trace with an
   independent reference. Compare the unconstrained result and GTE candidate on
   held-out trials, including deliberately wrong geometry and disturbances.
4. **Additional manifolds and providers.** Add one justified geometry at a time
   through the same substrate. Integrate sensitivity and separately declared
   stability providers where their assumptions apply. A C++ backend can implement
   the established contract after profiling identifies a concrete need.

An RTK/GNSS application would require its own observation model, receiver-data
contract, reference frame/datum and epoch handling, clock/ambiguity treatment,
uncertainty validation and independent positioning reference. Circle projection
does not supply those capabilities. TensorFlow Lattice, FPGA vendors and other
hardware/ML approaches are not selected by this foundation.
