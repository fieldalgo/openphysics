# Fixed

## English

- `galerkin`: **the surface radiation page states what the transient solves take.** In the transient solves the emissivity is constant and the ambient temperature may vary in time (the page said all radiation data were time-independent). Radiation between faces (`enclosure_radiation=`) belongs to the steady solves, planar 2D and 3D. `solve_transient_heat` and `solve_transient_heat_3d` have no such parameter, and passing it raises Python's `TypeError`. [Surface radiation](docs/packages/galerkin/thermal_radiation.md).

## 한국어

- `galerkin`: **표면 복사 문서가 과도 풀이가 받는 것을 밝힙니다.** 과도 풀이에서 방사율은 상수이고 주변 온도는 시간에 따라 바뀔 수 있습니다(문서는 복사 데이터 전체가 시간에 무관하다고 적고 있었습니다). 면 사이 복사(`enclosure_radiation=`)는 정상 풀이(2D 평면과 3D)의 인자입니다. `solve_transient_heat`와 `solve_transient_heat_3d`에는 이 인자가 없어서, 넘기면 Python의 `TypeError`가 납니다. [표면 복사](packages/galerkin/thermal_radiation.md).
