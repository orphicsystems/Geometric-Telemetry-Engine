# Geometric Telemetry Engine (GTE)

Part of **Notation Systems' computational instrumentation and evidence infrastructure** for industrial and cyber-physical systems.

## Organization

**Notation Systems Inc** is the parent organization: a scientific computing and systems engineering company developing computational instruments, software and interactive environments for understanding and building physical and virtual systems.

The company's development direction connects measurement, state estimation and sensor fusion, scientific modelling, simulation and execution, from materials and machines to interactive worlds.

| Division | Focus |
| --- | --- |
| **Notations Gaming** | Games, graphics, world building, interactive environments and gameplay simulation. |
| **Notations Manufacturing** | Design, machinery integration, process development, fabrication and production systems. |
| **Notations Laboratories** | Research and experimental validation in scientific computing, measurement, physics and chemistry modelling, materials and simulation. |

**Repository role:** Geometric Telemetry contributes declared geometric reconciliation and uncertainty propagation to **Notations Laboratories**. It supports broader measurement, state estimation and cyberphysical development through inspectable computational results. Physical use requires appropriate calibration, repeatable validation and operating envelopes; numerical results alone do not authorize machinery control.

## Instrument role

**Notation Systems develops evidence-backed industrial intelligence and computational instrumentation, connecting expert knowledge and observations to bounded, inspectable work.** Its domains remain **PAYLOAD** (physical operations, facilities, materials and logistics, including Caravan), **LANDSHARK** (land/site and spatial constraints), and **TRADEWIND** (contracts, prices and exposure). PayloadOS/ESM govern industrial evidence/state; Dossier Services packages scoped service outputs.

GTE owns **declared geometric reconciliation and conditional uncertainty propagation**. [Notations Systems Terminal (NET)](https://github.com/atomtrapping/Notations-Systems-Terminal) coordinates investigations without absorbing the geometry kernel. Existing NET / `net` / `ciw`, distribution/import identities and `gte.*` contracts remain intact. New workload families extend existing boundaries rather than replacing this repository or creating a universal plant model.

The intended expertise-amplification path is **expert input → reviewed specification → bounded execution → observations and checks → authorized integration/release**. Manufacturing, robotics, materials, GIS/remote sensing, DSP and analytics are workload families, not completed adapters. Notations Gaming is the firm's games/graphics/physics/simulation label; 1792 is a reference workload, not evidence that a declared circle models a physical system. Raw observations, geometric candidates, operation, execution and verification remain distinct. General capture and dependency-aware rebuilding remain targets; logical containers are not OS security sandboxes. Existing numerical assumptions and licences are unchanged. Evaluate accepted, integrated work alongside human effort, cost, rework and domain-specific validation.

[Stack map](https://github.com/atomtrapping/Notations-Systems-Terminal/blob/main/docs/STACK.md) · [Component role and interfaces](docs/STACK_ROLE.md)

**Constraint-based geometric reconciliation and uncertainty propagation.**

GTE provides declared geometric operations for the
[Notations Engineering Terminal (CIW)](https://github.com/atomtrapping/Notations-Systems-Terminal).
The executable foundation is a Python/NumPy circle reference operation: retain
telemetry and its joint covariance, compute a geometric reconciliation
candidate, expose the original mismatch and propagated uncertainty, and retain
the investigation through CIW.

It extends a composable scientific instrumentation stack for physical systems
with geometry, keeping frames, time, units, covariance and provenance attached
to computation while domain engines remain in their own repositories.

The current engine is a bounded Python/NumPy geometric operation. It does not
implement a C++ backend, dynamical estimator, GNSS/RTK solver, stability
certificate or production control system.

## Circle operation at a glance

```mermaid
flowchart TD
O["Observations and joint covariance"] --> V["Validate declared request"]
  G["Fixed circle, frame and metric"] --> V
  V -->|"invalid"| F["Explicit refusal"]
  V -->|"admitted"| P["Project onto circle"]
  P --> D["Residuals and tangent uncertainty"]
  D --> L{"Declared limits met?"}
  L -->|"yes"| E["Eligible candidate"]
  L -->|"no"| H["Held candidate and diagnostics"]
  E -. "separate record owner" .-> W["CIW investigation"]
  H -. "separate record owner" .-> W
```

Solid arrows show the implemented circle operation; dotted arrows mark CIW ownership across the existing adapter boundary. Observations remain intact. Eligibility concerns the declared correction and linearization limits; first-order tangent uncertainty is conditional on fixed, exact circle geometry.

[Instrumentation diagram atlas](https://github.com/atomtrapping/Notations-Systems-Terminal/blob/main/docs/DIAGRAMS.md).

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
[`Geometric-Telemetry-Engine`](https://github.com/atomtrapping/Notations-Telemetry-Engine).
The distribution name `geodesic-telemetry-engine`, Python namespace
`geodesic_telemetry`, and versioned `gte.*` contracts retain their existing
identifiers for compatibility. New documentation and CIW runtime bindings use
the canonical repository URL.

## Executable scope

| Capability | Current behavior |
| --- | --- |
| Operation | `gte.project-circle.v1` |
| Geometry | Two-dimensional circle, declared Euclidean metric, metre units and named frame |
| Observations | Up to 128 samples with explicit acquisition times and unique observation IDs |
| Uncertainty input | Full `2N × 2N` joint covariance; cross-sample correlations retained |
| Candidate | Euclidean nearest circle point for each sample |
| Diagnostics | Raw points, pre/post radial residuals, corrections, Jacobians and linearization ratios |
| Uncertainty output | Joint intrinsic tangent covariance, plus separate ambient covariance diagnostic |
| Geodesic diagnostic | Shortest signed circle arcs; antipodal ambiguity retained |
| Reconciliation | Candidate eligible or held against declared correction/linearization limits |
| Workbench | Pinned subprocess, separate identities, saved investigation, inspection and explicit replay |

Circle center and radius are declared **fixed and exact** in this version.
Covariance is a first-order propagation through projection, conditional on that
geometry; it is not calibrated posterior uncertainty. A zero projected residual
only establishes that the candidate lies on the declared circle. It does not
establish that the circle describes the physical system or that accuracy
improved.

## Run the reference operation

Use Python 3.11 or newer. From the GTE repository root:

```sh
python -m pip install -e '.[dev]'
python -m geodesic_telemetry project examples/circle.json
python -m geodesic_telemetry project examples/circle.json --output result.json
python -m pytest -q
```

The installed `gte project ...` command is equivalent. The fixture is synthetic;
it is not acquired sensor data or a qualified physical benchmark.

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
knowledge availability and separate freshness/`as_of` semantics are unsupported.

## Retain an investigation in CIW

Keep GTE and Notations Engineering Terminal (CIW) as separate checkouts. CIW's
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

## Documentation

- [Versioned operation contract](docs/CONTRACT.md)
- [Workbench integration boundary](docs/STACK_INTEGRATION.md)
- [Contributor invariants](CONTRIBUTING.md)

The existing [invariant corpus](validation/invariant-corpus-v1.json) is a declared
invariant citation, not an execution or proof receipt.
