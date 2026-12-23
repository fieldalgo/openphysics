# Changed

## English

- `simcase`: the `mechanics.thermoelastic3d` page gives the measured cause of its unmet convergence slopes: the meshes do not shrink exactly with `element_size`. Three checks registered afterwards take that into account; they are met, except the P1 displacement slope on meshloom (1.65 against 1.7, **registered, not met**). The earlier verdicts stay. No code changed. [Thermoelastic documents](docs/packages/simcase/mechanics_thermoelastic3d.md).

## 한국어

- `simcase`: `mechanics.thermoelastic3d` 페이지에 수렴 기울기가 미충족인 원인을 재서 적었습니다. 메시가 `element_size`를 그대로 따라 줄지 않습니다. 이를 반영해 새로 등록한 세 검사는 meshloom의 P1 변위 기울기(1.65, 기준 1.7, **등록, 미충족**)를 빼고 충족합니다. 이전 판정과 코드는 그대로입니다. [열탄성 문서](packages/simcase/mechanics_thermoelastic3d.md).
