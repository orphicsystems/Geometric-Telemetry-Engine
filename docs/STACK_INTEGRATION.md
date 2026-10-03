# Workbench integration boundary

Geometric Telemetry Engine provides `gte.project-circle.v1` through the
Computational Instrumentation Workbench (CIW) subprocess adapter. GTE owns the
numerical operation; CIW owns its runtime binding, retained investigation,
inspection, replay and separate evidence/operation/execution/result/verification
identities. The canonical repository is `atomtrapping/Notations-Telemetry-Engine`;
existing package names and operation identifiers remain compatible.

## Implemented flow

1. The caller declares observations, their complete joint covariance, acquisition
   coordinates, circle geometry and reconciliation limits.
2. CIW retains the request and invokes an explicitly bound GTE runtime. A saved
   request cannot select an executable or authorize execution.
3. GTE validates the declaration, computes a candidate and diagnostics, and
   returns scientific data or an explicit refusal.
4. CIW retains operation, execution and result records with separate identities.
   Inspection reads those records. Explicit replay creates a new execution from
   retained inputs under the recorded source binding.

The current integration is an offline batch operation. It does not implement
continuous acquisition, resampling, a real-time control loop, a domain-specific
viewport, a physical state estimator or a GNSS solver. The JSON protocol is
specified in [CONTRACT.md](CONTRACT.md). CIW's `src/ciw/adapter-runtimes.json`
records its required GTE revision; the two repositories retain separate source
and execution boundaries.

## Scientific records

| Boundary | Requirement |
| --- | --- |
| Source | Declared observations with retained source and observation identifiers |
| Coordinates | Explicit metric, named frame, coordinate order and metre units |
| Time | Acquisition offsets and half-open constraint validity under a recorded origin |
| Uncertainty | Full joint covariance with declared ordering, basis and source |
| Evidence | Original observations and covariance remain distinct from derived candidates |

The v1 request does not accept typed upstream estimates or geometry artifacts.
It performs no implicit unit/frame conversion, interpolation, calibration or
source reclassification. Circle center and radius are declared fixed and exact.

For `N` observations the input covariance is `2N × 2N` in sample-major `x,y`
order. Cross-sample blocks remain in the computation. The primary output is
`N × N` local arc-length tangent covariance with its basis and reference points.
The separate `2N × 2N` ambient diagnostic is generally singular. Both describe
first-order propagation through deterministic projection conditional on the
supplied model, not a calibrated posterior or improved physical accuracy.

## Result status

| Outcome | Meaning |
| --- | --- |
| Refused | Unsupported/invalid declaration or numerical evaluation failure |
| Candidate held | Candidate computed but at least one declared policy limit failed; reconciled points are absent |
| Candidate eligible | Candidate satisfies the declared correction and linearization limits |
| Numerical self-check | Computational circle/covariance diagnostic, without independent verification |

Eligibility does not authorize control actions, commit physical state or issue
a verification certificate. GTE does not replace calibration, estimation,
verification or downstream decision systems. A zero projected residual follows
from the construction and cannot establish whether the declared circle is the
correct physical model.
