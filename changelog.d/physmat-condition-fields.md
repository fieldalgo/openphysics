# Added

## English

- `physmat`, `simcase`: **the direction and frequency of a property are fields.** `Property.direction` (such as `"in_plane"` or `"ordinary_ray"`) is set for the FR-4, film and `Si` records, `Material.optical_direction` for the ordinary-ray indices of `Al2O3`, `MgF2`, `LiNbO3` and `TiO2`, `Property.mean` for values that are means over a range of temperature, and `Property.frequency` (a range in Hz, `(0, 0)` for a static value) for the permittivity of water. No value or source changes. `simcase material` reads them: a static permittivity goes to static physics only, and one stated at a frequency needs `--frequency`; a value along one direction needs `--direction`, and a refractive index is refused at a temperature that is not its data's. It also takes several records at once, such as `physmat:copper physmat:copper_electrical`, and refuses a property that two of them give and records of different materials. [Guide](docs/modeling/materials.md#put-a-library-material-into-a-document).

## 한국어

- `physmat`, `simcase`: **물성의 방향과 주파수를 필드로 둡니다.** FR-4, 필름, `Si` 레코드에는 `Property.direction`(`"in_plane"` 등)을, `Al2O3`, `MgF2`, `LiNbO3`, `TiO2`의 정상광 굴절률에는 `Material.optical_direction`을, 온도 구간의 평균값에는 `Property.mean`을, 물의 비유전율에는 `Property.frequency`(Hz 범위, 정적 값은 `(0, 0)`)를 넣었습니다. 값과 출처는 바뀌지 않습니다. `simcase material`이 이 필드를 읽어, 정적 비유전율은 정적 해석에만 주고 주파수에서 잰 값에는 `--frequency`를 요구합니다. 한 방향의 값에는 `--direction`이 필요하고, 데이터의 온도가 아닌 온도를 준 굴절률은 거부합니다. `physmat:copper physmat:copper_electrical`처럼 레코드를 여럿 받을 수도 있으며, 두 레코드에 함께 있는 물성과 서로 다른 재료의 레코드는 거부합니다. [안내](modeling/materials.md#라이브러리-재료를-문서에-넣기).
