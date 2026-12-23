# Fixed

## English

- `galerkin.thermoviscous_acoustics`: **the symmetry axis is found to rounding.** On an axisymmetric mesh whose axis nodes were not exactly at r = 0 (1e-20 m, say), both solvers took the axis for a no-slip, isothermal wall, without a warning. Nodes within 1e-12 of the largest radius now lie on the axis, as in `galerkin.axisymmetric_tm0`.

## 한국어

- `galerkin.thermoviscous_acoustics`: **대칭축을 반올림 오차까지 찾습니다.** 축대칭 메시의 축 절점이 정확히 r = 0이 아니면(예: 1e-20 m) 두 풀이기 모두 경고 없이 축을 등온 점착 벽으로 다뤘습니다. 이제 가장 큰 반지름의 1e-12 안에 있는 절점은 `galerkin.axisymmetric_tm0`에서처럼 축에 있는 것으로 봅니다.
