# Fixed

## English

- `galerkin`, `simcase`: **2D steady conduction and open-boundary 3D electrostatics no longer refuse large material ratios for lost digits.** Terminal currents and conductor charges came from `K V`, whose rounding grows with the conductivity or permittivity; valid problems could be refused from a ratio of about `1e5`. They now come from potential differences, with one correction by the same factor, and so does the derivative of a conduction solve with JAX or PyTorch. Results change at rounding level. The free residual is measured against the flux itself, which is stricter, a held node that lost its potential is refused, and the open-boundary capacitance is checked against the energy of the element fields ([conduction](docs/packages/galerkin/electric_steady2d.md), [open boundary](docs/packages/galerkin/electrostatics_3d_open.md)).
- `galerkin`: every 2D, 3D and open-boundary electrostatic solve compares its conductor charges with the flux of the element fields and refuses a disagreement above `1e-10`; so far only the capacitance matrix had such a check. It adds 10 to 17% to the CPU time of a small 2D solve and 2 to 5% in 3D ([details](docs/packages/galerkin/electrostatics_3d.md)).
- `galerkin`: when only one cavity mode of a degenerate pair is requested, its second derivative in JAX is NaN, like the first one; it was a silent zero ([details](docs/packages/galerkin/differentiation.md)).

## 한국어

- `galerkin`, `simcase`: **2D 정상 전도와 열린 경계 3D 정전기가 재료 비가 큰 문제를 자릿수 손실 때문에 거부하지 않습니다.** 단자 전류와 도체 전하를 `K V`로 구해 반올림 오차가 전도율이나 유전율에 비례해 커졌고, 비가 약 `1e5`를 넘으면 올바른 문제도 거부될 수 있었습니다. 이제 전위 차로 구하고 같은 분해로 한 번 보정하며, JAX·PyTorch로 푼 전도의 미분도 그렇게 구합니다. 결과는 반올림 수준에서 바뀝니다. 자유 잔차는 흐름 자체의 크기와 비교하므로 더 엄격하고, 정해 준 전위를 잃은 고정 노드는 거부하며, 열린 경계의 정전용량은 요소 전기장의 에너지와 비교해 검사합니다([전도](packages/galerkin/electric_steady2d.md), [열린 경계](packages/galerkin/electrostatics_3d_open.md)).
- `galerkin`: 2D·3D·열린 경계 정전기의 모든 풀이가 도체 전하를 요소 전기장의 흐름과 비교하고, `1e-10`을 넘게 다르면 거부합니다. 이런 검사는 지금까지 정전용량 행렬에만 있었습니다. 작은 2D 풀이의 CPU 시간이 10-17%, 3D는 2-5% 늘어납니다([자세히](packages/galerkin/electrostatics_3d.md)).
- `galerkin`: 겹친 공진기 모드 쌍 가운데 하나만 요청했을 때 그 모드의 2차 미분이 JAX에서 1차처럼 NaN입니다. 전에는 알림 없이 0이었습니다([자세히](packages/galerkin/differentiation.md)).
