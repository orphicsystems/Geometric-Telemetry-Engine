# Geometric Telemetry Engine in the instrumentation stack

Notation Systems develops computational instrumentation and evidence infrastructure for industrial and cyber-physical systems.
This component owns **geometric reconciliation and tangent uncertainty**. The [stack map](https://github.com/giasonpooni/Computational-Instrumentation-Workbench/blob/main/docs/STACK.md) locates all public components and distinguishes implemented paths from specifications and scaffolds.

## Current boundary

| Property | Scope |
| --- | --- |
| Implementation | Executable experimental circle operation |
| Workbench connection | Pinned circle investigation and replay |
| Inputs | 2D observations with acquisition times, full joint covariance and fixed exact circle geometry. |
| Outputs | Projection candidates, raw and corrected residuals, tangent covariance and circle-arc diagnostics. |

Projection onto a declared circle does not establish improved physical accuracy. The current operation is neither a dynamical estimator nor an RTK/GNSS solver.

## Coordinate and covariance flow

```mermaid
flowchart TD
O["Observed points in named frame"] --> P["Circle projection"]
  G["Exact center, radius and metric"] --> P
  P --> J["Projection Jacobians"]
  P --> T["Tangents at projected points"]
  J --> L["Joint map L from tangent rows"]
  T --> L
  C["Full joint covariance in x,y order"] --> CT["Joint arc-length tangent covariance"]
  L --> CT
  C --> CA["Ambient projected covariance"]
  J --> CA
  CT --> R["Result with bases, points and order"]
  CA --> R
  T --> R
  R -. "separate persistence boundary" .-> W["CIW records and explicit replay"]
```

Solid arrows show local computation; dotted arrows show the separate CIW boundary. The primary matrix is N by N in local arc-length coordinates, with a tangent basis and projected reference point per sample. The 2N by 2N ambient matrix is a generally singular diagnostic. Both retain cross-sample covariance and neither is a calibrated posterior. Original observations, residuals and antipodal arc ambiguity remain in the result contract.

[Instrumentation diagram atlas](https://github.com/giasonpooni/Computational-Instrumentation-Workbench/blob/main/docs/DIAGRAMS.md).

## Interoperability

Integrations use the component's documented contract and an explicit adapter. They preserve source observations, ordered quantities, units, coordinate/frame meaning, time semantics, missingness and declared uncertainty where applicable. An unimplemented field or conversion must be reported as unsupported rather than silently inferred.

Evidence identity names the source record; operation identity names the versioned computation; execution identity names an invocation; result identity names its output; verification identity names a scoped check. These are integration requirements, not a claim that every standalone repository already implements all five record types.

Display names and repository locations do not rename packages, schemas, operation IDs, retained corpus keys or historical runtime pins. CIW integrations use the exact source revisions named in its runtime manifests and operating guides; a provider's current default branch is not a substitute for that binding. Published numerical records retain their original run scope.

## Technical references

- [Overview and runnable instructions](../README.md)
- [docs/CONTRACT.md](CONTRACT.md)
- [docs/STACK_INTEGRATION.md](STACK_INTEGRATION.md)

Private customer state, deployment configuration and calibration knowledge are outside this public component description. Applicable repository licenses and source-data rights remain controlling; a shared stack identity is not a license grant or a change of repository visibility.
