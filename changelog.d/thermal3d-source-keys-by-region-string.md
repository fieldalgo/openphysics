# Added

## English

- `thermal.steady3d` and `thermal.transient3d` take `heat_source_density` keys as the geometry contract's region strings: a named region selection (meshloom route), a region name, or a feature id (the regions it owns). Every key names whole regions; a key that selects only part of a region, an ambiguous key, a key that selects nothing and two keys on one region are refused by name (`E-SELECTION-UNKNOWN`). Documents keyed by region name solve as before. To heat one layer, give the layer a `region`. [3D steady heat](docs/packages/simcase/thermal_steady3d.md#keys).

## 한국어

- `thermal.steady3d`와 `thermal.transient3d`가 `heat_source_density` 키를 형상 계약의 영역 문자열로 받습니다. 이름 붙인 영역 선택(meshloom 경로), 영역 이름, 또는 피처 id(그 피처가 가진 영역)입니다. 키는 언제나 영역 전체를 가리키며, 영역의 일부만 고르는 키, 모호한 키, 아무것도 고르지 않는 키, 한 영역의 두 키는 이름을 밝혀 거부합니다(`E-SELECTION-UNKNOWN`). 영역 이름으로 쓴 문서는 전과 같이 풉니다. 층 하나만 데우려면 그 층에 `region`을 줍니다. [3D 정상 열](packages/simcase/thermal_steady3d.md#키).
