# Changed

## English

- `galerkin`: curved (isoparametric) P2 electrostatics gains gates registered before their results: linear fields are reproduced to rounding on curved planar and axisymmetric meshes (errors at most 4e-15 against 1e-11), the quadratic map's Jacobian stays positive on a 231-point lattice of every curved triangle (smallest ratio 0.51 at the coarsest mesh), and a folded triangle is refused. [P2 electrostatics](docs/packages/galerkin/electrostatics_p2.md#curved-edges).

## 한국어

- `galerkin`: 곡선(등매개) P2 정전에 결과 전에 등록한 관문을 더했습니다. 곡선 평면·축대칭 메시에서 선형장을 반올림 수준으로 재현하고(1e-11 기준 대비 최대 4e-15), 모든 곡선 삼각형의 231점 격자에서 이차 사상의 Jacobian이 양수이며(가장 거친 메시에서 최소 비 0.51), 접힌 삼각형은 거부합니다. [P2 정전](packages/galerkin/electrostatics_p2.md#곡선-변).
