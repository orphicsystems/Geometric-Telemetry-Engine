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
