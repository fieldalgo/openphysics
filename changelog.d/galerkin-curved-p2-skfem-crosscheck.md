# Changed

## English

- `galerkin`: curved (isoparametric) P2 electrostatics is compared with stored scikit-fem values of the same discretization (a planar coax and an axisymmetric spherical capacitor, curved and straight-sided, four levels each). Capacitance and vertex potentials agree to rounding at every level except the coarsest curved spherical capacitor, where the two tools' quadrature points differ because the engine orients triangles counter-clockwise (1.4e-10 in capacitance, 2.3e-9 V in potential, recorded as misses of the 1e-10 gates); a second registration with records in the engine's counter-clockwise order agrees within 3.4e-14 at every level. [P2 electrostatics](docs/packages/galerkin/electrostatics_p2.md#curved-edges).

## 한국어

- `galerkin`: 곡선(등매개) P2 정전을 같은 이산의 scikit-fem 저장값과 비교합니다(평면 동축과 축대칭 구 축전기, 곡선과 직선 변, 각 네 단계). 커패시턴스와 꼭짓점 전위는 모든 단계에서 반올림 수준으로 일치합니다. 다만 가장 거친 곡선 구 축전기에서는 엔진이 삼각형을 반시계 방향으로 돌려 두 도구의 적분점이 달라지므로, 커패시턴스 1.4e-10, 전위 2.3e-9 V로 1e-10 관문에 미달로 기록합니다. 엔진의 반시계 순서로 만든 두 번째 등록의 저장값과는 모든 단계에서 3.4e-14 안에서 일치합니다. [P2 정전](packages/galerkin/electrostatics_p2.md#곡선-변).
