# Added

## English

- `galerkin`, `simcase`: **axisymmetric compressible flow** (nozzles, cones, blasts): `solve_compressible_flow_2d(..., coordinate_system="axisymmetric")` solves the Euler equations in (r, z) without swirl, with cell volumes r̄ A, face areas r_mid ds and the hoop-pressure source p A, which keep a uniform state uniform to 1.7e-14 on any mesh touching the axis; the axis takes no condition, and `CompressibleFlowAxisymmetricResult` gives `boundary_impulse` and the per-step `boundary_mass_flow`, `boundary_force` and `boundary_pressure_integral` over the full revolution. Every planar output is bitwise unchanged. `flow.compressible2d` takes an `axisymmetric` component: the side on r = 0 is the axis and naming it is refused, an inflow with a radial component on a side touching the axis is refused, and the summary's boundary totals are over the revolution (field layout `compressible-axisymmetric-p0-v1`). [Engine](docs/packages/galerkin/compressible_flow.md#axisymmetric-flow), [documents](docs/packages/simcase/compressible_flow2d.md).

## 한국어

- `galerkin`, `simcase`: **축대칭 압축성 유동**(노즐, 원뿔, 폭발): `solve_compressible_flow_2d(..., coordinate_system="axisymmetric")`가 선회 없는 (r, z)에서 Euler 방정식을 풉니다. 셀 부피 r̄ A, 면 넓이 r_mid ds, 둘레 압력 원천 p A로 축에 닿는 어떤 격자에서도 균일 상태가 1.7e-14 안에서 균일하게 남습니다. 축은 조건을 받지 않고, `CompressibleFlowAxisymmetricResult`는 `boundary_impulse`와 걸음마다의 `boundary_mass_flow`, `boundary_force`, `boundary_pressure_integral`을 한 바퀴 전체로 줍니다. 평면 출력은 모두 비트 단위로 그대로입니다. `flow.compressible2d`는 `axisymmetric` 구성 요소를 받습니다. r = 0의 변은 축이라 이름을 주면 거부하고, 축에 닿는 변에서 반지름 성분이 있는 유입은 거부하며, 요약의 경계 합계는 한 바퀴 전체입니다(필드 배치 `compressible-axisymmetric-p0-v1`). [엔진](packages/galerkin/compressible_flow.md#축대칭-유동), [문서](packages/simcase/compressible_flow2d.md).
