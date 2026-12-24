# Fixed

## English

- `galerkin`, `simcase`: **3D electrostatics no longer refuses large permittivity ratios for lost digits.** Conductor charges came from `K V`, whose rounding grows with the permittivity; from a ratio of about `1e4` a valid problem could be refused by the charge balance or capacitance checks. They now come from potential differences, with one correction by the same factor. Every result of `galerkin.electrostatics3d` changes at rounding level. The free residual is now measured against the flux itself, which is stricter, a held node that lost its potential is refused, and the capacitance matrix is checked against the energy of the element fields, which reads no reaction ([details](docs/packages/galerkin/electrostatics_3d.md)).

## 한국어

- `galerkin`, `simcase`: **3D 정전기가 유전율 비가 큰 문제를 자릿수 손실 때문에 거부하지 않습니다.** 도체 전하를 `K V`로 구해 반올림 오차가 유전율에 비례해 커졌고, 비가 약 `1e4`를 넘으면 올바른 문제도 전하 균형이나 정전용량 검사에 걸릴 수 있었습니다. 이제 전위 차로 구하고 같은 분해로 한 번 보정합니다. `galerkin.electrostatics3d`의 모든 결과가 반올림 수준에서 바뀝니다. 자유 잔차는 이제 흐름 자체의 크기와 비교하므로 더 엄격하고, 정해 준 전위를 잃은 고정 노드는 거부합니다. 정전용량 행렬은 반력을 읽지 않는 요소 전기장의 에너지와 비교해 검사합니다([자세히](packages/galerkin/electrostatics_3d.md)).
