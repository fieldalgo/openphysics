# Added

## English

- `galerkin`: **steady 3D heat takes surface radiation to the surroundings.** `solve_steady_heat_3d` accepts `radiation={face tag: (emissivity, ambient_temperature)}` with constant values, alone or with convection and flux on the same faces; Newton's method on the exact tangent solves it, and the result adds the outward radiative heat rate. Every emissivity 0 gives the solve without radiation bit for bit. Thermal contact and shape derivatives are refused with radiation, and the transient 3D solve does not take it yet. Verified against closed forms (second order) and scikit-fem (2e-15). [Steady 3D radiation](docs/packages/galerkin/thermal_radiation.md#steady-3d).

## 한국어

- `galerkin`: **정상 3D 열전도가 주변으로의 표면 복사를 받습니다.** `solve_steady_heat_3d`가 상수 값의 `radiation={면 태그: (emissivity, ambient_temperature)}`를 받으며, 같은 면의 대류·유속과 함께 쓸 수 있습니다. 정확한 접선의 Newton으로 풀고 결과에 외향 복사 열량이 더해집니다. 모든 방사율이 0이면 복사 없는 풀이와 비트까지 같습니다. 복사와 함께 열접촉·형상 미분은 거부하며, 과도 3D 풀이는 아직 받지 않습니다. 닫힌 꼴(2차)과 scikit-fem(2e-15)으로 검증했습니다. [정상 3D 복사](packages/galerkin/thermal_radiation.md#정상-3d).
