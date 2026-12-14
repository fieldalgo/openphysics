# Added

## English

- `galerkin`: **a temperature-dependent thermal conductivity k(T) in 3D transient heat.** `galerkin.transient_heat3d.solve_transient_heat_3d` takes a `ThermalConductivityModel` (alone or per region beside constants) with a constant heat capacity: k on each tetrahedron's mean nodal temperature, every backward-Euler interval solved by Newton's method on the exact tangent from the previous state; the result's `thermal_conductivity` is then the (S, M) history of k, with the per-interval `newton_residuals`. The steady limit reaches the Kirchhoff solution of a bar (9.0e-6 of ΔT, order 1.93) and the steady 3D k(T) solve (4e-16), a manufactured solution converges at order 1.80 in space, and scikit-fem on the same discretization agrees to 7e-14; the registered time-order gate is not met on its steps (registered, not met: orders 0.28, 0.74 < 0.9; pre-asymptotic with the midpoint-sampled source, diagnosed post hoc). Thermal contact and surface radiation are refused with a model. [k(T), transient 3D](docs/packages/galerkin/thermal_nonlinear_conductivity.md#transient-3d).

## 한국어

- `galerkin`: **3D 과도 열의 온도 의존 열전도도 k(T).** `galerkin.transient_heat3d.solve_transient_heat_3d`가 상수 열용량과 함께 `ThermalConductivityModel`(단독, 또는 상수 옆 영역별)을 받습니다. 사면체마다 절점 온도 평균의 k, 후진 Euler 구간마다 이전 상태에서 정확한 접선의 Newton이며, 이때 결과의 `thermal_conductivity`는 k의 (S, M) 이력이고 구간별 `newton_residuals`가 함께 옵니다. 정상 극한이 막대의 Kirchhoff 해(ΔT의 9.0e-6, 차수 1.93)와 정상 3D k(T) 풀이(4e-16)에 닿고, 제조해가 공간 1.80차로 수렴하며, 같은 이산화의 scikit-fem과 7e-14로 맞습니다. 등록한 시간 차수 관문은 그 걸음에서 미달입니다(등록했으나 미달: 차수 0.28, 0.74 < 0.9; 중점 표본 원천으로 점근 전, 사후 진단). 모델이면 열 접촉과 표면 복사는 거부합니다. [k(T), 과도 3D](packages/galerkin/thermal_nonlinear_conductivity.md#과도-3d).
