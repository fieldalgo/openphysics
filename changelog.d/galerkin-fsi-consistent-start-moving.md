# Fixed

## English

- `galerkin`: **`solve_transient_fsi_2d(consistent_start=True)` refuses an interface that moves at the first instant.** On a mesh moving at time[0], the fluid's start acceleration satisfies B a_f = −(dB/dt) u₀. The coupled start solved B a_f = 0 and returned a wrong start without a warning (a ring in an annulus: +0.054 against the exact −0.477). It now raises ValueError when `initial_solid_velocity` moves the interface. Start with the interface at rest, or use the default start. [2D FSI](docs/packages/galerkin/fsi.md#transient-coupling).

## 한국어

- `galerkin`: **`solve_transient_fsi_2d(consistent_start=True)`가 첫 시각에 움직이는 경계면을 거절합니다.** time[0]에 움직이는 격자에서는 유체의 시작 가속도가 B a_f = −(dB/dt) u₀를 만족합니다. 일관된 시작은 B a_f = 0을 풀어서 경고 없이 틀린 시작을 돌려주었습니다(환형 유체 속 고리: 정확한 값 −0.477에 대해 +0.054). 이제 `initial_solid_velocity`가 경계면을 움직이면 ValueError를 냅니다. 경계면을 정지시킨 채로 시작하거나, 기본 시작을 쓰십시오. [2D FSI](packages/galerkin/fsi.md#비정상-연성).
