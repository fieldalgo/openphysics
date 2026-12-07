# Added

## English

- `galerkin`: **a temperature-dependent thermal conductivity k(T) in 2D transient heat.** `galerkin.transient_heat.solve_transient_heat` takes a `ThermalConductivityModel` (alone or per region beside constants) with a constant heat capacity: k on each triangle's mean nodal temperature, every backward-Euler step solved by Newton's method on the exact tangent from the previous state, radiation in the same Newton, planar and axisymmetric; the result's `thermal_conductivity` is then the (Nt, M) history of k on the triangles, with the per-step `newton_residuals`. A travelling exact solution is reproduced to 2e-15 of ΔT, a manufactured solution converges at order 2.00 in space and 1.0 in time, scikit-fem on the same discretization agrees to 5e-14, and the steady limit matches the steady k(T) solve to 6e-15; a constant model's first step takes 3 Newton corrections against the registered 2 (recorded as a failed gate). [k(T), transient 2D](docs/packages/galerkin/thermal_nonlinear_conductivity.md#transient-2d).

## 한국어

- `galerkin`: **2D 과도 열의 온도 의존 열전도도 k(T).** `galerkin.transient_heat.solve_transient_heat`가 상수 열용량과 함께 `ThermalConductivityModel`(단독, 또는 상수 옆 영역별)을 받습니다. 삼각형마다 절점 온도 평균의 k, 후진 Euler 걸음마다 이전 상태에서 정확한 접선의 Newton, 복사도 같은 Newton, 평면·축대칭이며, 결과의 `thermal_conductivity`는 이때 삼각형 k의 (Nt, M) 이력이고 걸음별 `newton_residuals`가 함께 옵니다. 이동 정확해를 ΔT의 2e-15로 재현하고, 제조해가 공간 2.00·시간 1.0차로 수렴하며, 같은 이산화의 scikit-fem과 5e-14, 정상 극한이 정상 k(T) 풀이와 6e-15로 맞습니다. 상수 모델의 첫 걸음은 등록한 2 대신 Newton 보정 3번이 듭니다(실패한 관문으로 기록). [k(T), 과도 2D](packages/galerkin/thermal_nonlinear_conductivity.md#과도-2d).
