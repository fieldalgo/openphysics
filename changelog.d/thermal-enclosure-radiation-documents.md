# Added

## English

- `simcase`: **`thermal.steady2d` planar region documents and `thermal.steady3d` documents take `enclosure_radiation`**, `{boundary: {"emissivity": e, "ambient_temperature": T}}`: the listed boundaries (a cavity, the gap between two bodies) exchange grey diffuse radiation with each other and the surroundings through galerkin's view factors. The summary adds the inputs and the total `outward_enclosure_radiative_heat_rate(_per_depth)`, which the heat balance counts; the result format and arrays do not change. Refused by name: axisymmetric components, the transient kinds, rectangle documents, one boundary in both `radiation` and `enclosure_radiation`, and more than 3000 listed faces in 3D (`E-DOMAIN`, before any view factor). Studio's heat routes refuse a nonempty `enclosure_radiation` by name; the screens are unchanged. Two black strips at d/w = 0.1 give the crossed-strings view factor 0.904988 to 2.2e-9 ([details](docs/packages/simcase/thermal_enclosure_radiation.md)).

## 한국어

- `simcase`: **`thermal.steady2d` 평면 영역 문서와 `thermal.steady3d` 문서가 `enclosure_radiation`을 받습니다.** `{경계: {"emissivity": e, "ambient_temperature": T}}`로 나열한 경계(공동, 두 물체 사이 틈)가 galerkin의 시야 인자로 서로, 그리고 주변과 회색 확산 복사를 주고받습니다. 요약에 입력과 합계 `outward_enclosure_radiative_heat_rate(_per_depth)`가 더해지고 열수지가 이를 셉니다. 결과 형식과 배열은 바뀌지 않습니다. 축대칭 구성 요소, 과도 종류, 사각형 문서, 한 경계를 `radiation`과 `enclosure_radiation`에 함께 준 경우, 3D에서 나열 면 3000개 초과(`E-DOMAIN`, 시야 인자 계산 전)는 이름으로 거부합니다. Studio 열 경로는 비어 있지 않은 `enclosure_radiation`을 이름으로 거부하며 화면은 바뀌지 않습니다. d/w = 0.1인 검은 띠 두 개는 교차선 시야 인자 0.904988을 2.2e-9까지 줍니다([자세히](packages/simcase/thermal_enclosure_radiation.md)).
