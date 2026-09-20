# Circle reference operations

Two operations are executable and both remain supported:

| Operation | Declared geometry | Request / result schema |
| --- | --- | --- |
| `gte.project-circle.v1` | `fixed_exact` string; center and radius carry no uncertainty | `gte.circle-request.v1` / `gte.circle-result.v1` |
| `gte.project-circle.v2` | declared joint Gaussian over `[center_x, center_y, radius]` | `gte.circle-request.v2` / `gte.circle-result.v2` |

v2 does not replace v1 and does not reinterpret `fixed_exact`. A v1 request is
refused by v2 and a v2 request is refused by v1; the adapter dispatches on the
operation ID and the standalone CLI dispatches on the declared request schema.
Every v1 rule below still holds for v2 except where the v2 section states a
difference.

# Circle reference operation v1

`gte.project-circle.v1` is a deterministic **geometric reconciliation candidate**
operation. It is not a dynamical estimator, GNSS solver, verification certificate,
or authorization to replace observations. Python/NumPy is the executable reference;
the original C++ backend direction remains an extension behind the same contract.

The current project display name is **Geometric Telemetry Engine (GTE)**.
The canonical repository is `giasonpooni/Geometric-Telemetry-Engine`; historical
package names and the operation's stable identifiers are unchanged. Geodesic
diagnostics are one operation family within its geometric scope.

## Request

`gte.circle-request.v1` has exactly these fields:

```json
{
  "schema": "gte.circle-request.v1",
  "observations": {
    "source_id": "synthetic-circle-fixture",
    "observation_ids": ["sample-0", "sample-1"],
    "time_origin": "2026-01-15T12:00:00Z",
    "time_s": [0.0, 1.0],
    "points_m": [[1.01, 0.0], [0.0, 0.99]],
    "coordinate_frame": "bench-plane",
    "quantity_order": ["x", "y"],
    "unit": "m",
    "covariance": {
      "matrix": [[0.0001,0,0,0],[0,0.0001,0,0],[0,0,0.0001,0],[0,0,0,0.0001]],
      "ordering": "sample-major:x,y",
      "unit": "m^2",
      "meaning": "joint_observation_covariance",
      "source": "declared synthetic noise model"
    }
  },
  "constraint": {
    "constraint_id": "reference-circle",
    "version": "1",
    "kind": "circle",
    "metric": "euclidean",
    "coordinate_frame": "bench-plane",
    "center_m": [0.0, 0.0],
    "radius_m": 1.0,
    "valid_time_s": [0.0, 2.0],
    "geometry_uncertainty": "fixed_exact"
  },
  "policy": {"max_correction_m": 0.05, "max_linearization_ratio": 0.1}
}
```

The input is bounded to 128 samples, finite numbers, nonnegative strictly
increasing sample times, timezone-aware time origin, unique observation IDs,
metres in one matching named frame, and a symmetric positive semidefinite full
`2N × 2N` covariance. No cross-sample independence is inferred: all cross blocks
are supplied. A zero covariance is an explicit exact-observation assumption.
Constraint validity is half-open `[from,to)` in seconds relative to the same
time origin; validity is evaluated at acquisition, never against the wall clock.
Missing/unknown fields, wrong frames/units/order, unsupported models or uncertain
geometry, malformed covariance, a point at the circle centre, and invalid
constraint validity refuse the operation. No automatic unit/frame conversion.

Covariance validation refuses negative marginal variances and nonzero cross
terms attached to an exactly zero variance. Positive-variance coordinates are
normalized by their own standard deviations before symmetry and PSD checks,
using relative tolerance `1e-10` in correlation coordinates. Thus a large
variance cannot hide an invalid smaller block. Only admitted roundoff-sized
asymmetry is symmetrized for computation; the originally supplied matrix remains
in the result. No eigenvalue clipping, diagonalization or jitter is applied.
The projection rejects distances at or below `1e-12 m + 1e-12 * radius`, or an
eight-machine-epsilon coordinate-resolution floor, whichever is larger.
Antipodal direction ambiguity uses `1e-12 rad` tolerance.

## Computation and result

For each sample `d = x-c`, `rho = norm(d)`, `u = d/rho`:

* `p = c + R u` is the Euclidean nearest point on the declared circle.
* `J = (R/rho)(I-u u^T)` is the projection derivative.
* `t = (-u_y,u_x)` is the positive (counterclockwise) unit tangent at `p`.
* `L_i = t_i^T J_i`; `C_t = L C L^T` is the primary **joint local arc-length
  tangent covariance**, `N × N`, in `m^2`, one coordinate per sample.
* `C_ambient = blockdiag(J_i) C blockdiag(J_i)^T` is an ambient diagnostic,
  generally rank deficient. It is not a full-rank posterior.

Both covariances are first-order propagation of the supplied observation
covariance through a deterministic projection, conditional on exact fixed
geometry. They are not calibrated posterior uncertainty or evidence of improved
accuracy. Tangent axes, projected reference points, ordering, sample times,
frames, sources and limitations accompany the matrices.

`gte.circle-result.v1` contains `source_id`, `source_observation_ids`, `time_s`, `time_origin`,
`coordinate_frame`, `observed_points_m`, `projected_points_m`,
`reconciled_points_m`, `constraint`, `policy`, `diagnostics`, `uncertainty`,
`geodesic_steps`, `reconciliation`, and `self_checks`.

`diagnostics` retains signed radial residuals before and after projection,
correction vectors/norms, Jacobians and `linearization_ratio`:
`sqrt(max_eigenvalue(C_ii))/rho_i`. Exceeding either policy limit holds the entire
candidate batch: `reconciliation.status = "held"` and
`reconciled_points_m = null`; otherwise status is `"eligible"` and the reconciled
array is a copy of the projected candidate. Eligibility is only against these
declared limits, not physical validation. The candidate and diagnostics remain
visible when held. Projection cannot erase the original mismatch.

`uncertainty` keys are `method`, `input_joint_covariance`,
`tangent_joint_covariance`, `ambient_joint_covariance`, `tangent_bases`,
`reference_points_m`, `ordering`, `unit`, `coordinate_frame`, `source`,
`geometry_uncertainty`, `limitations`. Ordering is `"sample-major:arc_length"`
for the tangent matrix; the input and ambient matrices use
`"sample-major:x,y"` as declared in the input and in `ambient_ordering`.

`geodesic_steps` contains `signed_arc_m` and `ambiguous` arrays of length `N-1`.
Each entry is the shortest signed circle arc between projected samples; an
antipodal pair has two equal shortest arcs, so its signed value is `null` and
`ambiguous` is true. These are geometric diagnostics, not an assumption that the
physical system followed a geodesic between measurements. No winding count,
motion model, interpolation, filtering, smoothing or velocity is inferred.

`self_checks` describe numerical circle satisfaction and covariance symmetry;
they never create a verification identity. CIW owns evidence/operation/execution/
result/verification identities and persistence; this engine returns scientific
data or an explicit refusal and never commits canonical physical state.

## Execution protocol

`python -m geodesic_telemetry.ciw_adapter` accepts one UTF-8 JSON object on stdin:

```json
{"schema":"ciw.adapter-request.v1","operation_id":"gte.project-circle.v1","inputs":{"schema":"gte.circle-request.v1","observations":{},"constraint":{},"policy":{}}}
```

The complete input object above replaces the abbreviated `inputs`. A successful
response is `{schema:"ciw.adapter-response.v1",status:"ok",data:RESULT}`; a refusal
is `{schema:"ciw.adapter-response.v1",status:"refused",refusal:{code,message}}`.
Both are normal protocol responses (exit 0). The standalone CLI exits 2 on a
refusal. The adapter rejects duplicate keys and nonfinite JSON numbers. This
small batch protocol does not claim completion of CIW's future streaming ABI.


# Circle reference operation v2: declared uncertain geometry

`gte.project-circle.v2` keeps every v1 rule for observations, frames, units,
acquisition validity, bounds, refusals, policy holds and arc ambiguity. One
declaration changes: the circle's center and radius are an *estimate* with a
declared covariance instead of an exact constant. It is still a declaration
about the constraint, not a measurement of it, and still not a posterior.

## Request

`gte.circle-request.v2` has exactly the fields `schema`, `observations`,
`constraint`, `observation_geometry_cross_covariance` and `policy`. The
`observations` object is byte-for-byte the v1 observation record, so the same
evidence can be submitted to either operation. Two declarations are added and
one is replaced:

```json
{
  "schema": "gte.circle-request.v2",
  "constraint": {
    "constraint_id": "synthetic-rotary-bench-circle",
    "version": "2",
    "kind": "circle",
    "metric": "euclidean",
    "coordinate_frame": "bench-plane",
    "center_m": [0.0124301929, -0.0069625534],
    "radius_m": 0.2499062675,
    "valid_time_s": [0.0, 60.0],
    "geometry_uncertainty": {
      "kind": "declared_joint_gaussian",
      "parameter_order": ["center_x", "center_y", "radius"],
      "unit": "m",
      "covariance": {
        "matrix": [[1.22e-08, -1.07e-09, -7.50e-10],
                   [-1.07e-09, 1.07e-08, 5.30e-10],
                   [-7.50e-10, 5.30e-10, 5.70e-09]],
        "ordering": "geometry:center_x,center_y,radius",
        "unit": "m^2",
        "meaning": "geometry_parameter_covariance",
        "source": "Gauss-Newton geometric circle fit to 24 calibration points"
      },
      "estimation_basis": "empirical_estimate",
      "reference": "estimated from a calibration draw disjoint from these observations"
    }
  },
  "observation_geometry_cross_covariance": {
    "matrix": [[0, 0, 0], "... 2N rows ..."],
    "ordering": "rows:sample-major:x,y|columns:geometry:center_x,center_y,radius",
    "unit": "m^2",
    "meaning": "observation_geometry_cross_covariance",
    "source": "declared zero: the calibration and held-out draws are independent"
  },
  "policy": {
    "max_correction_m": 0.01,
    "max_linearization_ratio": 0.05,
    "max_geometry_relative_sigma": 0.02
  }
}
```

`geometry_uncertainty` is an object with exactly `kind`, `parameter_order`,
`unit`, `covariance`, `estimation_basis` and `reference`. Only
`declared_joint_gaussian` is supported. Parameter order is exactly
`[center_x, center_y, radius]` in metres, so the `3 x 3` block mixes two
position variances and one length variance in one declared ordering. The v1
`fixed_exact` string is refused here with a message naming v1, and this object
is refused by v1.

`estimation_basis` must agree with the declared numbers:

| Basis | Required declaration | Refusal if violated |
| --- | --- | --- |
| `declared_exact_synthetic` | geometry block and cross block are exactly zero | `geometry_uncertainty_inconsistent` |
| `empirical_estimate` | at least one strictly positive geometry variance | `geometry_uncertainty_inconsistent` |

A deliberately exact synthetic circle therefore cannot be presented as an
estimate of a physical one, or the reverse. `reference` is a required nonempty
description of where the geometry came from; it is retained in the result and
is not interpreted.

`observation_geometry_cross_covariance` is a required `2N x 3` block. An
exactly zero matrix is the explicit independence declaration, exactly as a
zero observation covariance is the explicit exact-observation assumption in v1.
Omitting it is a refusal, never an assumption of independence.

The three blocks are assembled into one `(2N+3) x (2N+3)` joint matrix:

```text
joint[:2N,:2N] = observation    joint[:2N,2N:] = cross
joint[2N:,:2N] = cross.T        joint[2N:,2N:] = geometry
```

and the **assembled** matrix is admitted by the v1 covariance rules. Two
individually valid blocks joined by an impossible correlation are refused with
`input_covariance`; no block is rescaled, clipped or decorrelated to make the
joint fit. Requests remain bounded to 128 samples.

## Computation and result

Write `d = x - c`, `rho = ||d||`, `u = d/rho`, `J = (R/rho)(I - u u^T)`. For
`p = c + R u` the derivatives against the joint parameter vector
`[x_0, y_0, ..., x_{N-1}, y_{N-1}, c_x, c_y, R]` are

```text
dp_i/dx_i = J_i        dp_i/dc = I - J_i        dp_i/dR = u_i
```

with every other observation block zero. The geometry columns are shared by all
samples. `A` stacks these rows into `2N x (2N+3)`; `t_i = (-u_iy, u_ix)` and
`n_i = u_i` are the tangent and outward radial directions at the reference
point. Contracting `A` onto them gives arc-length rows `L_t` and radial rows
`L_n`, and every reported covariance is `M C M^T` for one of these maps:

| Result key | Map | Shape | Meaning |
| --- | --- | --- | --- |
| `tangent_joint_covariance` | `L_t` | `N x N` | local signed arc length, as in v1 |
| `radial_joint_covariance` | `L_n` | `N x N` | signed distance from the declared circle |
| `tangent_radial_cross_covariance` | `L_t C L_n^T` | `N x N` | not symmetric, not a covariance alone |
| `ambient_joint_covariance` | `A` | `2N x 2N` | `x,y` diagnostic |
| `signed_arc_joint_covariance` | arc rows | `(N-1) x (N-1)` | adjacent shortest arcs |
| `radial_residual_joint_covariance` | residual rows | `N x N` | pre-projection `rho - R` |

Two structural consequences follow from the derivatives and are checked by the
test suite rather than asserted here:

* The radius column of `L_t` is zero and the observation columns of `L_n` are
  zero. A candidate already lies on the declared circle, so observation noise
  cannot move it radially; **all** of its radial uncertainty comes from the
  declared geometry. Under v1 that radial uncertainty is identically zero.
* The ambient covariance is no longer rank `N`. With uncertain geometry its
  rank is `N + 3` at most, because the three shared parameters restore motion
  in the normal direction. `ambient_covariance_rank` reports the numerical rank.

`tangent_covariance_terms` and `radial_covariance_terms` split each propagated
matrix into `observation`, `geometry` and `cross` parts that sum back to it.
The observation and geometry parts are separately positive semidefinite; the
cross part is symmetric and generally indefinite, and is reported rather than
discarded. The geometry part has rank at most three for any batch size, so it
does not fall as more samples are collected under the same declared geometry.
`shared_geometry_tangent_variance_fraction` and
`shared_geometry_radial_variance_fraction` report its trace share.

`diagnostics` keeps every v1 field and adds `geometry_jacobians`,
`geometry_parameter_order`, `offset_sigma_m`, `center_relative_sigma`,
`radius_relative_sigma`, `geometry_relative_sigma`, `bilinear_ratio`,
`radial_residual_sigma_m`, `radial_residual_joint_covariance` and
`normalized_radial_residual`.

`linearization_ratio` changes meaning in v2. The quantity that must stay small
is the uncertainty of the **offset** `d_i = x_i - c`, whose covariance is
`C_xixi - C_xic - C_cxi + C_cc`, divided by `rho_i`. With exact geometry this
reduces to the v1 definition. `bilinear_ratio` is
`(sigma_R/R) * linearization_ratio`, the size of the neglected `dR du` product.

`normalized_radial_residual` divides the **pre**-projection residual by the
standard deviation the declared joint covariance predicts for it. It is the
model-consistency diagnostic: the post-projection residual is zero by
construction and can never test the model. It is a first-order consistency
number under the declared model, not a verification, not a decision, and not a
policy input.

`policy` gains `max_geometry_relative_sigma`, which bounds
`max(sigma_center_max, sigma_R)/R`. Exceeding it adds
`geometry_uncertainty_limit_exceeded` to `reconciliation.reasons` and holds the
whole candidate batch, like the v1 limits. A hold is a declared-policy outcome
and is not a model check.

`geodesic_steps` gains `signed_arc_sigma_m`. An arc between antipodal
candidates has no determined angle, so its sigma, its row and its column in
`signed_arc_joint_covariance` are `null` rather than a chosen branch; the
remaining arcs keep their joint block. Every arc shares the declared radius, so
arcs stay correlated through it.

## Execution protocol

The adapter contract is unchanged. Select the operation with
`"operation_id": "gte.project-circle.v2"` and supply a
`gte.circle-request.v2` object as `inputs`. Mismatching the operation ID and
the request schema is refused with `input_schema`; an unknown operation ID is
refused with `operation_unavailable`. The standalone CLI reads the declared
request schema and selects the matching operation without upgrading anything.
