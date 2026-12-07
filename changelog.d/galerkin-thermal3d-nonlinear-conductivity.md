# Added

## English

- `galerkin`: **a temperature-dependent thermal conductivity k(T) in steady 3D heat.** `galerkin.thermal3d.solve_steady_heat_3d` takes the `ThermalConductivityModel` of the 2D solve (alone or per region beside constants), evaluates k on each tetrahedron's mean nodal temperature and solves by Newton's method on the exact tangent with direct sparse solves, together with surface radiation and natural convection in one solve; thermal contact and `motion` are refused with a model. Measured on meshes refined in every direction: a Kirchhoff bar and a three-dimensional Kirchhoff field converge at second order (2.3e-6 and 8.8e-9 of the span at the finest), scikit-fem on the same discretization agrees to 2e-14 with and without radiation; the registered quadratic-convergence constant is exceeded on the finest bar (16084 against 1e4, recorded as a failed gate). [k(T) in steady heat](docs/packages/galerkin/thermal_nonlinear_conductivity.md#steady-3d).

## 한국어

- `galerkin`: **정상 3D 열전도의 온도 의존 열전도도 k(T).** `galerkin.thermal3d.solve_steady_heat_3d`가 2D 풀이의 `ThermalConductivityModel`(단독, 또는 상수 옆 영역별)을 받아 사면체마다 절점 온도 평균에서 k를 계산하고, 표면 복사·자연 대류와 한 풀이에서 직접 희소 풀이의 정확한 접선 Newton으로 풉니다. 모델과 열 접촉·`motion`은 거부합니다. 모든 방향으로 세분한 메시에서 측정: 키르히호프 막대와 3차원 키르히호프 장이 2차로 수렴(가장 고운 메시에서 폭의 2.3e-6, 8.8e-9), 같은 이산화의 scikit-fem과 복사 유무 모두 2e-14로 일치. 가장 고운 막대에서 등록한 2차 수렴 상수를 넘음(1e4에 대해 16084, 실패한 관문으로 기록). [정상 열의 k(T)](packages/galerkin/thermal_nonlinear_conductivity.md#정상-3d).
