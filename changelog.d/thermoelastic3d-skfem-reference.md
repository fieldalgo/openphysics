# Added

## English

- `simcase`: **an independent scikit-fem reference for `mechanics.thermoelastic3d`.** On the same mesh, scikit-fem P1 heat and elasticity, with its own temperature, matches our displacement, per-tetrahedron stress, support reactions, temperature and heat rates within 8.6e-13 (gate 1e-9) on card 1 with a fixed face and rollers, the powered bar with six rollers, card 1 with a 3-2-1 roller set, and card 2's geometry on the builder route with an inward heat flux. On the roller set, the registered per-support reaction check failed because each support's net reaction is zero by statics and its normalizer was round-off; the nodal reactions, registered after that result, agree within 1.6e-13. The v3 reference integrates shared-node traction per support (XS1 maximum difference 9.60e-14). The reference confirms one free motion for two cubes touching at an edge and three at a point. [3D thermal stress](docs/packages/simcase/mechanics_thermoelastic3d.md#independent-reference-scikit-fem-on-the-same-mesh).

## 한국어

- `simcase`: **`mechanics.thermoelastic3d`를 독립 scikit-fem 참조와 비교합니다.** 같은 메시 위에서 자체 온도를 쓰는 scikit-fem P1 열·탄성 풀이가, 고정 면과 roller가 있는 카드 1, 여섯 roller의 가열 막대, 3-2-1 roller 카드 1, 유입 열유속이 있는 builder 경로의 카드 2 형상에서 우리 변위, 사면체별 응력, 지지 반력, 온도, 열전달률과 8.6e-13 안으로 일치합니다(기준 1e-9). roller 묶음에서는 지지마다 순반력이 정역학상 0이라 정규화 값이 반올림 오차였으므로, 등록한 지지별 반력 검사가 실패했습니다. 그 결과 뒤 등록한 노드 반력은 1.6e-13 안으로 일치합니다. v3 참조는 공유 노드의 표면력을 지지별로 적분합니다(XS1 최대 차이 9.60e-14). 참조 강성의 자유 운동은 두 정육면체가 모서리에서 만날 때 1개, 한 점에서 만날 때 3개입니다. [3D 열응력](packages/simcase/mechanics_thermoelastic3d.md#독립-참조-같은-메시-위-scikit-fem).
