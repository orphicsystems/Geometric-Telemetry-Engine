# Geometric Telemetry Engine (GTE)

**Constraint-based geometric reconciliation and uncertainty propagation.**

GTE provides declared geometric operations for the
[Computational Instrumentation Workbench](https://github.com/giasonpooni/Computational-Instrumentation-Workbench).
The executable foundation is a Python/NumPy circle reference operation: retain
telemetry and its joint covariance, compute a geometric reconciliation
candidate, expose the original mismatch and propagated uncertainty, and retain
the investigation through CIW.

Two operations are executable. `gte.project-circle.v1` treats the circle as
exact. `gte.project-circle.v2` treats the circle as an estimate with a declared
joint covariance over `[center_x, center_y, radius]`, transported together with
the observations so the three shared parameters stay correlated across the
batch. v2 does not replace v1 and does not reinterpret `fixed_exact`.

It extends a composable scientific instrumentation stack for physical systems
with geometry, keeping frames, time, units, covariance and provenance attached
to computation while domain engines remain in their own repositories.

The original C++/manifold engine proposal is preserved in
[`docs/ORIGINAL_DESIGN.md`](docs/ORIGINAL_DESIGN.md). A C++ backend remains a
future implementation option. The current engine is a bounded geometric
operation, not a dynamical estimator, GNSS/RTK solver, stability certificate or
production control system.

## Technical naming

The project now uses **Geometric Telemetry Engine** as its technical display
name. Geometry includes constraint projection, coordinate representations,
tangent uncertainty and geodesic diagnostics. A geodesic is a more specific
metric-dependent curve; its presence does not imply that physical telemetry
evolves by free geodesic motion.

The current capability is an **experimental geometric reconciliation operation
provider**. Its first operation projects observations onto a declared circle and
propagates their joint covariance. A telemetry estimator, sensor-fusion engine,
GNSS solver and stability-verification runtime each require additional models
and validation and are not present capabilities.

The canonical repository is
[`Geometric-Telemetry-Engine`](https://github.com/giasonpooni/Geometric-Telemetry-Engine).
The distribution name `geodesic-telemetry-engine`, Python namespace
`geodesic_telemetry`, and versioned `gte.*` contracts retain their existing
identifiers for compatibility. New documentation and CIW runtime bindings use
the canonical repository URL.

## Executable scope

| Capability | `gte.project-circle.v1` | `gte.project-circle.v2` |
| --- | --- | --- |
| Geometry | Two-dimensional circle, declared Euclidean metric, metre units and named frame | Same |
| Declared geometry uncertainty | `fixed_exact`; uncertain geometry refused | Joint Gaussian over `[center_x, center_y, radius]` in metres |
| Observations | Up to 128 samples with explicit acquisition times and unique observation IDs | Same record, unchanged |
| Uncertainty input | Full `2N × 2N` joint observation covariance | Assembled `(2N+3) × (2N+3)` joint matrix; the `2N × 3` cross block is required |
| Candidate | Euclidean nearest circle point for each sample | Same |
| Diagnostics | Raw points, pre/post radial residuals, corrections, Jacobians, linearization ratios | Adds geometry Jacobians, offset-based linearization ratio, geometry relative sigma and standardized pre-projection residuals |
| Uncertainty output | Joint tangent covariance plus rank-deficient ambient diagnostic | Adds radial, tangent–radial cross, arc and residual covariances, and an observation/geometry/cross term split |
| Geodesic diagnostic | Shortest signed circle arcs; antipodal ambiguity retained | Adds per-arc sigma and a joint arc covariance, unset at antipodal pairs |
| Reconciliation | Eligible or held against correction/linearization limits | Adds a geometry relative-sigma limit |
| Workbench | Pinned subprocess, separate identities, saved investigation, inspection and explicit replay | Same seam; the CIW pin and adapter binding are separate work |

In v1 the circle center and radius are declared **fixed and exact**. In v2 they
are a declared estimate, and the declaration must say which it is:
`estimation_basis` is `declared_exact_synthetic` or `empirical_estimate`, and it
is refused when it disagrees with the numbers supplied.

Covariance in both versions is first-order propagation through a deterministic
projection, conditional on the declared model. It is not calibrated posterior
uncertainty. A zero projected residual only establishes that the candidate lies
on the declared circle. It does not establish that the circle describes the
physical system or that accuracy improved. The quantity that can test the model
is the **pre**-projection residual standardized by its predicted sigma, which
v2 reports as `normalized_radial_residual`.

## Run the reference operation

Use Python 3.11 or newer. From the GTE repository root:

```sh
python -m pip install -e '.[dev]'
python -m geodesic_telemetry project examples/circle.json
python -m geodesic_telemetry project examples/circle-uncertain.json
python -m geodesic_telemetry project examples/circle.json --output result.json
python -m pytest -q
python validation/constraint_experiment.py --trials 600
```

The installed `gte project ...` command is equivalent. The CLI selects the
operation from the declared request schema and never upgrades a request.

Both fixtures are synthetic; neither is acquired sensor data or a qualified
physical benchmark. `examples/circle-uncertain.json` is the first trial of the
constraint experiment described below, regenerated from its seed.

The CLI prints the complete JSON response. Exit `0` means computation succeeded;
inspect `data.reconciliation.status` to distinguish an eligible candidate from
one held by policy. For a held candidate, projected points and diagnostics remain
visible while `reconciled_points_m` is `null`. An invalid or unsupported request
returns an explicit refusal and standalone exit `2`.

The [versioned contract](docs/CONTRACT.md) specifies every input field, covariance
ordering, validity rule, output and adapter status. Unknown fields, unsupported
models/units/frames, malformed covariance and an undefined center projection are
refused. Constraint validity is evaluated at acquisition over a half-open
interval; current wall-clock time does not alter historical replay. Constraint
knowledge availability and a separate freshness/`as_of` model are future work.

## The constraint experiment

`validation/constraint_experiment.py` is the reproducible experiment behind the
v2 operation. Per trial it fits a circle to a calibration draw, runs the
operation on a **disjoint** held-out draw using that estimated geometry, and
compares the reconciled candidate with the reference circle that generated both.
It exits nonzero when the declared arm loses coverage or when a deliberately
wrong constraint goes undetected, and CI runs it on every push.

The reference circle is declared synthetically. Nothing here has measured a
bench, a rotary mechanism or any other physical object; a physical constraint
experiment is Phase 3 work. What the experiment does establish is that the
geometry is genuinely *estimated* rather than declared, that the comparison is
against data the estimate never saw, and that the first-order uncertainty
covers the held-out reference error at the stated level. Its committed run is
[`validation/constraint-experiment-report.json`](validation/constraint-experiment-report.json).

## Retain an investigation in CIW

Keep GTE and CIW as separate checkouts. CIW's
`src/ciw/adapter-runtimes.json` records the required GTE commit. Use that exact
clean GTE checkout; an unrecognized source revision is refused. From the CIW
repository root, with the GTE checkout at `../gte`:

```sh
python -m pip install -e '.[dev]'
python -m ciw geodesic create --inputs ../gte/examples/circle.json --gte-repo ../gte --output-dir results/gte
python -m ciw geodesic inspect results/gte/workspace.json
python -m ciw geodesic replay results/gte/workspace.json --gte-repo ../gte --output-dir results/gte-replay
```

The external Python runtime must have NumPy installed. CIW can be given an
explicit `--python` interpreter for creation and replay. Read-only inspection
does not execute GTE. Explicit replay recomputes retained inputs under the source
binding and records a new execution; it does not replace the original evidence.

CIW owns evidence, operation, execution, result and verification identities. GTE
returns scientific data or a refusal and does not commit canonical physical
state. Numerical self-checks do not create verification claims. This increment
uses the existing headless batch seam and does not add a GTE-specific Godot view
or a real-time telemetry loop.

## Geometry and covariance

For an observation `x`, center `c`, radius `R`, `d = x - c`, `rho = ||d||` and
`u = d / rho`, the projected candidate and Jacobian are

```text
p = c + R u
J = (R / rho) (I - u uᵀ)
```

The counterclockwise unit tangent is `t = (-u_y, u_x)`. Stacking each local
`tᵀJ` into the joint observation map `L` gives `C_t = L C Lᵀ`, the primary
`N × N` covariance of local arc-length tangent coordinates. The ambient
`2N × 2N` covariance uses the block-diagonal projection Jacobian and is generally
rank deficient. Both retain cross-sample blocks, coordinate ordering and bases.

Shortest-arc diagnostics describe geometry between candidates. They do not infer
the physical path, dynamics, velocity, interpolation or winding count. At an
antipodal pair, the signed shortest arc is ambiguous and remains unset.

### Uncertain geometry

When the circle is itself an estimate, the candidate also responds to the
declared parameters:

```text
dp/dx = J        dp/dc = I - J        dp/dR = u
```

The observation blocks stay block diagonal, but the three geometry columns are
shared by every sample. Two consequences matter more than the extra matrices:

* A candidate already lies on the declared circle, so observation noise cannot
  move it radially. Its **entire** radial uncertainty comes from the declared
  geometry, and v1 reports that quantity as exactly zero.
* The geometry term has rank at most three however many samples are collected.
  It does not average away like independent measurement noise, and the ambient
  covariance stops being rank deficient because the normal direction is
  restored.

v2 reports each propagated covariance split into observation, geometry and
cross terms that sum back to it, so the shared contribution is inspectable
rather than asserted.

## Development phases

1. **Executable foundation:** circle operation, joint covariance, candidate
   holds/refusals and a retained CIW investigation. Delivered.
2. **Constraint validity and uncertain geometry:** a versioned joint
   covariance contract for uncertain center/radius with shared and
   cross-covariance terms, and a reproducible reference experiment. Delivered
   in this repository; the CIW adapter binding and runtime pin for the v2
   operation are not yet updated.
3. **One real trace and domain extension:** establish acquisition/calibration,
   frames and an independent reference; compare candidates on held-out trials
   and deliberately wrong constraints.
4. **Additional manifolds and providers:** add justified geometry, sensitivity
   and separately scoped stability providers through the same substrate. Add a
   C++ backend only against a measured need and the retained reference contract.

The next implementation instructions and acceptance evidence are in
[`docs/CLAUDE_HANDOFF.md`](docs/CLAUDE_HANDOFF.md). Ownership boundaries for RCI,
FSRT, JSPT, PLSR, CSE and the rest of the stack are in
[`docs/STACK_INTEGRATION.md`](docs/STACK_INTEGRATION.md). The existing
[`invariant corpus`](validation/invariant-corpus-v1.json) remains a declared
invariant citation, not an execution or proof receipt.
