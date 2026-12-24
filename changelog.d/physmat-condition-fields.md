# Added

## English

- `physmat`, `simcase`: **the direction and frequency of a property are fields.** `Property.direction` (`"in_plane"`, `"through_thickness"`) is set for the FR-4 and film records, and `Property.frequency` (a range in Hz, `(0, 0)` for a static value) for the permittivity of water. No value or source changes. `simcase material` reads them: a static permittivity goes to static physics only, and one stated at a frequency needs `--frequency`. It also takes several records at once, such as `physmat:copper physmat:copper_electrical`, and refuses a property that two of them give. [Guide](docs/modeling/materials.md#put-a-library-material-into-a-document).

## 한국어

- `physmat`, `simcase`: **물성의 방향과 주파수를 필드로 둡니다.** FR-4와 필름 레코드에는 `Property.direction`(`"in_plane"`, `"through_thickness"`)을, 물의 비유전율에는 `Property.frequency`(Hz 범위, 정적 값은 `(0, 0)`)를 넣었습니다. 값과 출처는 바뀌지 않습니다. `simcase material`이 이 필드를 읽어, 정적 비유전율은 정적 해석에만 주고 주파수에서 잰 값에는 `--frequency`를 요구합니다. `physmat:copper physmat:copper_electrical`처럼 레코드를 여럿 받을 수도 있으며, 두 레코드에 함께 있는 물성은 거부합니다. [안내](modeling/materials.md#라이브러리-재료를-문서에-넣기).
