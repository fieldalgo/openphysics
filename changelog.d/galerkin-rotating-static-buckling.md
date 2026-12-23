# Added

## English

- `galerkin`: **`rotating_modes3d` tells when the static state has already buckled.** With `prestress_displacement`, the results of `solve_rotating_modes_3d`, `campbell_diagram_3d` and `critical_speeds_3d` have `unstable_static_modes`, the modes in which the static loads and the centrifugal force buckle the solid on those supports alone. Spin softening is not counted, so a rotor above its critical speed is not reported. Frequencies are unchanged. [Spinning 3D solids](docs/packages/galerkin/rotating_modes3d.md).

## 한국어

- `galerkin`: **`rotating_modes3d`가 정적 상태의 좌굴을 알려 줍니다.** `prestress_displacement`를 주면 `solve_rotating_modes_3d`, `campbell_diagram_3d`, `critical_speeds_3d`의 결과에 `unstable_static_modes`가 있습니다. 정적 하중과 원심력이 그 지지만으로 고체를 좌굴시키는 모드의 수입니다. 스핀 연화는 세지 않으므로 임계 속도 위의 회전체는 걸리지 않습니다. 진동수는 그대로입니다. [회전하는 3D 고체](packages/galerkin/rotating_modes3d.md).
