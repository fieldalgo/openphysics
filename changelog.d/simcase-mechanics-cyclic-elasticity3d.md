# Added

## English

- `simcase`: **`mechanics.cyclic_elasticity3d` documents: static displacement and stress of a wheel from one sector.** The sector is that of `mechanics.cyclic_modes3d`. Loads may repeat in every sector (centrifugal force, tractions, pressures) or differ between sectors: `wheel_traction` and `wheel_body_force_density` take a vector for all sectors or for single ones by number, such as a force on one blade or the weight across the axis. The summary gives the reaction and its moment for the whole wheel. [Static loads](docs/packages/simcase/mechanics_cyclic3d.md#static-loads)

## 한국어

- `simcase`: **`mechanics.cyclic_elasticity3d` 문서: 바퀴의 정적 변위와 응력을 한 조각으로 구합니다.** 조각은 `mechanics.cyclic_modes3d`와 같습니다. 하중은 원심력, 면력, 압력처럼 모든 조각에 똑같이 걸리거나 조각마다 다를 수 있습니다. `wheel_traction`과 `wheel_body_force_density`에 모든 조각의 벡터나 번호로 고른 조각의 벡터를 주며, 날개 하나에 준 힘이나 축에 수직인 무게가 그 예입니다. 요약에는 바퀴 전체의 반력과 그 모멘트가 있습니다. [정적 하중](packages/simcase/mechanics_cyclic3d.md#static-loads)
