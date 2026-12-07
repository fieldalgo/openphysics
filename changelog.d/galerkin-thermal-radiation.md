# Added

## English

- `galerkin`: **steady and transient 2D heat take surface radiation to the surroundings.** `solve_steady_heat` and `solve_transient_heat` accept `radiation={tag: (emissivity, ambient_temperature)}`: those edges lose emissivity·σ·(T⁴ − T_amb⁴) (σ from `scipy.constants`, absolute K), alone or with convection and flux on the same edges, planar or axisymmetric. Newton's method on the exact tangent 4·emissivity·σ·T³ solves the steady problem and every backward-Euler step; a failure raises the named `RadiationNewtonError`. Results add the outward radiative heat rate and the Newton residuals; every emissivity 0 gives the solve without radiation bit for bit. Verified against closed forms (second order in space, first order in time) and scikit-fem (2e-15). NumPy values only; 3D, view factors and spectral emissivity are not covered. [Surface radiation](docs/packages/galerkin/thermal_radiation.md).

## 한국어

- `galerkin`: **정상·과도 2D 열전도가 주변으로의 표면 복사를 받습니다.** `solve_steady_heat`와 `solve_transient_heat`가 `radiation={tag: (emissivity, ambient_temperature)}`를 받습니다. 그 변은 emissivity·σ·(T⁴ − T_amb⁴)(σ는 `scipy.constants`, 절대 온도 K)를 잃으며, 같은 변의 대류·유속과 함께 쓸 수 있고 평면·축대칭 모두 됩니다. 정상 문제와 후진 Euler 각 걸음은 정확한 접선 4·emissivity·σ·T³의 Newton으로 풀고, 실패하면 이름 있는 `RadiationNewtonError`를 냅니다. 결과에 외향 복사 열량과 Newton 잔차가 더해지고, 모든 방사율이 0이면 복사 없는 풀이와 비트까지 같습니다. 닫힌 꼴(공간 2차, 시간 1차)과 scikit-fem(2e-15)으로 검증했습니다. NumPy 값만 받으며 3D·형상 계수·스펙트럼 방사율은 다루지 않습니다. [표면 복사](packages/galerkin/thermal_radiation.md).
