# Added

## English

- `galerkin`: **quadratic (P2) magnetostatics with nonlinear B-H materials.** `solve_magnetostatics(..., element_order=2, magnetic_material=...)` (planar and axisymmetric, straight-sided or with `curved_edges`) evaluates the nonlinear energy at Dunavant's degree-4 points with an exact Newton tangent; `incremental_inductance_matrix` takes `element_order` and `curved_edges`. Against closed forms the energy and flux linkage converge at order 4 (finest errors 1e-8 to 2e-10, 1/100 of P1 or better); two registered Newton gates miss at the light saturation level, where the residual reaches round-off one iterate before the correction does. A conductor on curved triangles now spreads its current over their curved area. [2D magnetostatics](docs/packages/galerkin/magnetostatics.md#p2-with-nonlinear-b-h-materials).

## 한국어

- `galerkin`: **비선형 B-H 재료를 받는 2차(P2) 정자기.** `solve_magnetostatics(..., element_order=2, magnetic_material=...)`(평면과 축대칭, 직선 변이나 `curved_edges`)는 비선형 에너지를 Dunavant 차수 4 점에서 계산하고 정확한 Newton 접선을 씁니다. `incremental_inductance_matrix`도 `element_order`와 `curved_edges`를 받습니다. 닫힌 해와 비교하면 에너지와 쇄교 자속이 차수 4로 수렴합니다(가장 고운 오차 1e-8~2e-10, P1의 1/100 이하). 얕은 포화 수준에서는 잔차가 수정량보다 한 반복 먼저 반올림 바닥에 닿아 등록한 Newton 관문 둘이 미달입니다. 곡선 삼각형 위의 도체는 이제 전류를 곡선 넓이로 나눠 줍니다. [2D 정자기](packages/galerkin/magnetostatics.md#비선형-b-h-재료의-p2).
