# Added

## English

- `simcase`: **`em.electrostatics2d` documents: conductors held at fixed potentials in linear dielectrics on the material regions of a `2d` or `axisymmetric` component**, solved with galerkin's P1 electrostatic solver. Materials give a real `relative_permittivity` (default 1); the physics entry gives `prescribed_electric_potential` (`{boundary: volts}`, at least one), each name one conductor; other boundaries are insulated and reported. **A node two names share takes the potential of the name written first**; the summary counts these nodes. Results: potential, E and D, the charge on each conductor and the stored energy (per depth with totals for the depth, or over the revolution). Free charge, `element_order`, an open boundary and the capacitance matrix are refused by name. Examples `em_electrostatics_two_layer_capacitor.json` and `em_electrostatics_coax_axisymmetric.json` ([details](docs/packages/simcase/em_electrostatics2d.md)).

## 한국어

- `simcase`: **`em.electrostatics2d` 문서: `2d` 또는 `axisymmetric` 구성 요소의 재료 영역에서 선형 유전체 안의 정해진 전위 도체**를 galerkin의 P1 정전기 풀이기로 풉니다. 재료는 실수 `relative_permittivity`(기본값 1), 물리 항목은 `prescribed_electric_potential`(`{경계: 볼트}`, 하나 이상)을 주며 이름 하나가 도체 하나입니다. 나머지 경계는 절연이며 알립니다. **두 이름이 함께 갖는 절점은 먼저 적힌 이름의 전위를 받고**, 요약이 그런 절점을 셉니다. 결과: 전위, E와 D, 도체별 전하와 저장 에너지(깊이당과 깊이 합계, 또는 회전 전체). 자유 전하, `element_order`, 열린 경계, 정전 용량 행렬은 이름으로 거부합니다. 예제 `em_electrostatics_two_layer_capacitor.json`, `em_electrostatics_coax_axisymmetric.json`([자세히](packages/simcase/em_electrostatics2d.md)).
