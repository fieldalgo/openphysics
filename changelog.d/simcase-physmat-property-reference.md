# Added

## English

- `simcase`: **a local material can take its `thermal_conductivity` from a physmat temperature table: `"thermal_conductivity": "physmat:aluminum_vs_temperature"`.** This works in every heat kind that reads a table (`thermal.steady2d` and `thermal.transient2d` region documents, `thermal.steady3d`, `thermal.transient3d`). The record gives its other properties itself, so transient heat can now use physmat's tables with its own constant volumetric heat capacity. In a steady document the form gives the whole-record reference's results.
  - The table is the record's printed points, linear and not extrapolated. A record that gives the property as one constant, as its source's printed equation (Inconel 718) or not at all is refused with the reason, and no equation is sampled into a table.
  - Before the solve, an initial, prescribed or ambient temperature outside the table's entered range is refused naming the record, the range and the temperature (`E-DOMAIN`).
  - A temperature that leaves a table during a transient step now names the step's times, for local tables too.
  - The summary's `thermal_conductivity_model` names the record, its uncertainty and its source ([details](docs/packages/simcase/thermal_conductivity_table.md#one-property-from-physmat)).

## 한국어

- `simcase`: **로컬 재료가 `thermal_conductivity`를 physmat 온도 표에서 받을 수 있습니다: `"thermal_conductivity": "physmat:aluminum_vs_temperature"`.** 표를 읽는 모든 열 종류(`thermal.steady2d`·`thermal.transient2d` 영역 문서, `thermal.steady3d`, `thermal.transient3d`)에서 됩니다. 기록이 나머지 물성을 직접 주므로, 과도 열도 이제 자신의 상수 체적 열용량과 함께 physmat의 표를 씁니다. 정상 문서에서는 기록 전체 참조와 같은 결과를 냅니다.
  - 표는 기록의 인쇄 점이며 선형이고 외삽하지 않습니다. 그 물성을 상수 하나로, 출처가 인쇄한 식으로(Inconel 718) 주거나 아예 주지 않는 기록은 이유와 함께 거부하고, 식을 표로 샘플링하지 않습니다.
  - 풀이 전에 표의 입력된 범위 밖에 있는 초기·지정·주변 온도는 기록, 범위, 온도를 밝혀 거부합니다(`E-DOMAIN`).
  - 과도 걸음 중 온도가 표를 벗어나면 이제 그 걸음의 시각을 밝힙니다. 로컬 표도 같습니다.
  - 요약의 `thermal_conductivity_model`이 기록, 불확도, 출처를 밝힙니다([자세히](packages/simcase/thermal_conductivity_table.md#물성-하나를-physmat에서)).
