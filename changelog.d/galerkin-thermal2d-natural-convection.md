# Added

## English

- `galerkin`: **natural convection with a temperature-dependent coefficient in steady 2D heat, planar and axisymmetric.** `solve_steady_heat(..., natural_convection={edge tag: (h0, ambient_temperature)})` makes the edges lose h0 |T − T_amb|^n (T − T_amb), n = 1/4 by default or a third entry in [0, 1]; h0 and the ambient may be callbacks like radiation's pair. Solved with the shared Newton loop on the exact tangent (in one solve with radiation when both are given); the result adds `outward_natural_convective_heat_rate` (per depth in planar results) to the heat balance. Checked against 1D, axisymmetric and manufactured closed forms (nodes to 1e-15 on a linear plate; L2 orders 1.81–2.00 on uniform refinement) and against scikit-fem (2.0e-15 and 4.7e-15; gate 1e-9). Every h0 0 is the solve without it, bit for bit. Steady only. [Natural convection, steady 2D](docs/packages/galerkin/thermal_radiation.md#natural-convection-ht-steady-2d).

## 한국어

- `galerkin`: **정상 2D 열(평면·축대칭)에 온도 의존 계수의 자연 대류.** `solve_steady_heat(..., natural_convection={변 태그: (h0, ambient_temperature)})`로 변이 h0 |T − T_amb|^n (T − T_amb)를 잃습니다. 기본 n = 1/4이거나 셋째 값으로 [0, 1] 안의 n을 주며, h0와 주변 온도는 복사의 쌍처럼 callback일 수 있습니다. 공용 Newton 반복으로 정확한 접선에서 풀고(복사와 함께면 한 풀이), 결과의 `outward_natural_convective_heat_rate`(평면은 깊이당)가 열 균형에 들어갑니다. 1D·축대칭·제조해 닫힌 꼴(선형 판 절점 1e-15, 균일 세분 L2 차수 1.81–2.00)과 scikit-fem(2.0e-15, 4.7e-15, 문턱 1e-9)으로 확인했습니다. 모든 h0가 0이면 없는 풀이와 비트까지 같습니다. 정상만 받습니다. [자연 대류, 정상 2D](packages/galerkin/thermal_radiation.md#자연-대류-ht-정상-2d).
