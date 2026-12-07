# Added

## English

- `galerkin`: **natural convection with a temperature-dependent coefficient in steady 3D heat.** `solve_steady_heat_3d(..., natural_convection={face tag: (h0, ambient_temperature)})` makes the faces lose h0 |T − T_amb|^n (T − T_amb), with n = 1/4 by default (laminar natural convection) or a third entry in [0, 1]. It is solved with radiation's Newton method on the exact tangent, alone or in one solve with radiation, from the solution with the constant coefficient h0 · max(1 K, largest |T_D − T_amb|)^n. `SteadyHeat3DResult.outward_natural_convective_heat_rate` (W) enters the heat balance. Checked against 1D closed forms (nodes to 1e-15 on a linear plate, L2 orders 1.96–2.00 with a source) and against scikit-fem (temperatures 9.8e-12, rates 4.2e-10; gate 1e-9). Every h0 0 is the solve without it, bit for bit. [Natural convection](docs/packages/galerkin/thermal_radiation.md#natural-convection-ht-steady-3d).

## 한국어

- `galerkin`: **정상 3D 열에 온도 의존 계수의 자연 대류.** `solve_steady_heat_3d(..., natural_convection={면 태그: (h0, ambient_temperature)})`로 면이 h0 |T − T_amb|^n (T − T_amb)를 잃습니다. 기본 n = 1/4(층류 자연 대류)이고, 셋째 값으로 [0, 1] 안의 n을 줍니다. 복사의 정확한 접선 Newton으로 풀며, 복사와 함께면 한 풀이로 풉니다. 시작은 상수 계수 h0 · max(1 K, 가장 큰 |T_D − T_amb|)^n의 해입니다. `SteadyHeat3DResult.outward_natural_convective_heat_rate`(W)는 열 균형에 들어갑니다. 1D 닫힌 해(선형 판 절점 1e-15, 원천이 있을 때 L2 차수 1.96–2.00)와 scikit-fem(온도 9.8e-12, 열률 4.2e-10, 문턱 1e-9)으로 확인했습니다. 모든 h0가 0이면 없는 풀이와 비트까지 같습니다. [자연 대류](packages/galerkin/thermal_radiation.md#자연-대류-ht-정상-3d).
