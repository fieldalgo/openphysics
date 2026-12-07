# Added

## English

- `galerkin`: **a temperature-dependent thermal conductivity k(T) in 2D steady heat.** `galerkin.thermal.solve_steady_heat` takes a `ThermalConductivityModel` (alone or per region beside constants), evaluates k on each triangle's mean nodal temperature and solves by Newton's method on the exact tangent, with every steady boundary condition and surface radiation, planar and axisymmetric; failures raise `HeatNewtonError` (radiation's `RadiationNewtonError` is now its subclass, one shared loop). Measured against the Kirchhoff solution on an annulus (5.6e-6 of ΔT, order 1.99) and scikit-fem on the same discretization (1e-14); on the registered slab and shell meshes, refined along one direction only, the order stays below the registered 1.8 (recorded as failed gates). [k(T) in 2D steady heat](docs/packages/galerkin/thermal_nonlinear_conductivity.md).

## 한국어

- `galerkin`: **2D 정상 열전도의 온도 의존 열전도도 k(T).** `galerkin.thermal.solve_steady_heat`가 `ThermalConductivityModel`(단독, 또는 상수 옆 영역별)을 받아 삼각형마다 절점 온도 평균에서 k를 계산하고, 정상의 모든 경계 조건과 표면 복사와 함께 평면·축대칭에서 정확한 접선의 Newton으로 풉니다. 실패는 `HeatNewtonError`(복사의 `RadiationNewtonError`는 이제 그 하위 클래스, 루프 하나 공유). 원환의 키르히호프 해(ΔT의 5.6e-6, 차수 1.99)와 같은 이산화의 scikit-fem(1e-14)으로 확인했고, 한 방향으로만 세분한 등록 슬래브·껍질 메시에서는 차수가 등록한 1.8 아래로 남습니다(실패한 관문으로 기록). [2D 정상 열의 k(T)](packages/galerkin/thermal_nonlinear_conductivity.md).
