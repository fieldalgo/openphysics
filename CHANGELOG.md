# Changelog

All ten OpenPhysics distributions (`galerkin`, `galerkin-refsol`, `meshine`,
`meshloom`, `gmshio`, `physmat`, `simcase`, `sipi`, Studio's CAD worker `openphysics-cad-worker` and the
`openphysics` meta distribution) share one version number; a release uploads all of them to PyPI. This file records what each release changes.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
[한국어](docs/locales/ko/pages/changelog.md)

## Stability in 0.x

0.x releases are alphas.

- The Python API of every package may change in any minor release (0.1 to 0.2).
  Patch releases (0.1.x) fix bugs and are not meant to change the API.
- What does not change in 0.x is how the Python API states units and names. The
  public functions, classes and results of physmat, galerkin and refsol take and
  return SI values under physmat registry names (`physmat.units`). A quantity
  is a keyword argument with no dimensional default, and text in place of a
  number raises `TypeError`. Their complex values follow exp(-i omega t): a passive loss has a
  non-negative imaginary part. `galerkin.kernels`, `physmat.kernels` and every
  module or name that starts with an underscore are internal: they keep units of
  their own, and simcase and sipi may call them, but they carry no promise and may
  change in any release. The names that the units and naming batch removed get
  no alias: no release carried them.
- The JSON model document format `"openphysics": "0.3"` is a contract: a document
  that is valid in this format keeps validating and keeps its meaning. A change
  that would break that gets a new format version. Format 0.2 documents are not
  read: every reader refuses one by name (`E-FORMAT` at `openphysics`, with what to
  write instead).
- Saved result format and field layout identifiers, such as
  `thermal.steady2d-result-v3` or `cavity3d-edge-v2`, are contracts: a file
  carrying an identifier keeps that layout. A changed layout gets a new identifier.
- Every identifier that results, Studio payloads and adapters carried before the
  units and naming batch is retired. A retired identifier is never given to
  another layout, and `simcase.export` refuses a file that carries a retired field
  layout by name (`simcase.export.RETIRED_LAYOUTS` names the layout that replaced
  each one):
  - result formats: `thermal.steady2d-result-v1`, `thermal.steady2d-result-v2`,
    `thermal.transient2d-result-v1`, `thermal.transient2d-result-v2`,
    `thermal.steady2d-regions-result-v1`, `thermal.transient2d-regions-result-v1`,
    `thermal.axisymmetric-regions-result-v1`,
    `thermal.axisymmetric-transient-regions-result-v1`, `electric.steady2d-result-v1`,
    `joule.steady2d-result-v1`, `joule.temperature2d-result-v1`,
    `electric.steady2d-regions-result-v1`, `joule.steady2d-regions-result-v1`,
    `mechanics.elasticity2d-result-v1`, `mechanics.thermoelastic2d-result-v1`,
    `mechanics.elasticity2d-regions-result-v1` and
    `mechanics.thermoelastic2d-regions-result-v1`;
  - field layouts: `thermal2d-p1-node-cell-v1`, `thermal2d-p1-node-cell-boundary-v2`,
    `thermal2d-transient-p1-node-cell-v1`, `thermal2d-transient-p1-node-cell-boundary-v1`,
    `thermal2d-p1-node-cell-regions-v1`, `thermal2d-transient-p1-node-cell-regions-v1`,
    `thermal-axisymmetric-p1-node-cell-regions-v1`,
    `thermal-axisymmetric-transient-p1-node-cell-regions-v1`, `electric-joule2d-p1-v1`,
    `electric2d-p1-node-cell-regions-v1`, `electric-joule2d-p1-node-cell-regions-v1`,
    `mechanics2d-p1-v1`, `thermoelastic2d-p1-v1`, `mechanics2d-p1-regions-v1`,
    `thermoelastic2d-p1-regions-v1`, `em-modes2d-p1-node-centroid-v1`,
    `em-modes2d-subspace-raw-v1`, `cavity3d-edge-v1` and `cavity3d-edge-complex-v1`;
  - result schemas and field representations: `openphysics.modes2d/2`,
    `openphysics.pml-candidates/1`, `vector-edge-nodal-v1`,
    `vector-subspace-edge-nodal-v1`, `pml-scalar-nodal-v1` and `pml-vector-edge-nodal-v1`;
  - Studio payloads and adapters: `studio-thermal-steady-v1`,
    `studio-thermal-steady-regions-v1`, `studio-thermal-transient-v1`,
    `studio-thermal-transient-regions-v1`, `studio-thermal-transient-frame-v1`,
    `studio-thermal-transient-history-v1`, `optical-fixed-v1`, `optical-rectangle-v2`,
    `optical-rectangle-v3`, `optical-shapes-v4` and `optical-shapes-v5`.

- The physics provider protocol of `simcase.providers` (protocol version 1, entry-point
  group `openphysics.providers`): its recorded surface (`simcase/provider_protocol_1.json`
  and the behaviour the contract tests hold, listed in
  [what protocol 1 holds fixed](docs/packages/simcase/providers.md#what-protocol-1-holds-fixed))
  breaks in 0.x only with a new protocol version, and simcase keeps reading protocol 1 for
  at least one minor release after the release that adds protocol 2. The rest of the
  protocol is unstable in 0.x and may change in any minor release. A provider declares
  the protocol version it implements, and simcase lists a provider of another version as
  unavailable, by name.

What each package implements, and its limits, is in the
[overview](docs/overview.md).

## [Unreleased]

## [0.0.2] - 2026-12-31

The first release of the OpenPhysics packages on PyPI. [What is in the first release](docs/first-release.md) says what it
solves, how the answers were checked and what its limits are.

- `pip install openphysics` installs the product without the two programs below and needs Python 3.12 or later. Each package also installs on its own.
- `pip install "openphysics[cad]"` adds `meshloom`, the 3D mesher, and Studio's CAD worker, which opens STEP files. Both are compiled programs, released for Linux (x86-64 and ARM), macOS (Apple silicon and Intel) and Windows (x86-64).
- On Python 3.15 the install leaves out PyAMG, which has no wheel for it yet: large 3D models take longer there, and Studio refuses some large second-order CAD models.
- Version 0.0.1 of every name was an empty name reservation.

What was recorded before this release is in [changes before the first release](CHANGELOG-before-first-release.md).
