# Added

## English

- `simcase`: **a local material can take its `electrical_conductivity` from a physmat sigma(T) table: `"electrical_conductivity": "physmat:copper_vs_temperature"`.** This works in the Joule kinds that evaluate sigma at a temperature (`joule.temperature2d` region documents, `joule.steady3d`, `joule.transient3d`). The table is read as physmat gives it: 1/sigma linear between the printed points, nothing extrapolated, with -sigma^2 times the resistivity slope as Newton's derivative.
  - An initial, prescribed or ambient temperature outside the table is `E-DOMAIN` before the solve, naming the record and its range. A solve that leaves the table is `E-DOMAIN` at `materials.<m>.electrical_conductivity`, naming the reached temperatures (and the iteration or time step in 3D).
  - A record without such a table is refused with the reason, and so is a `linear_resistivity` key beside the reference (two definitions).
  - The summary names the record, its interpolation, range, uncertainty and source ([details](docs/packages/simcase/electric_joule.md#a-physmat-sigmat-table)).

## 한국어

- `simcase`: **로컬 재료가 `electrical_conductivity`를 physmat σ(T) 표에서 받을 수 있습니다: `"electrical_conductivity": "physmat:copper_vs_temperature"`.** 온도에서 σ를 평가하는 Joule 종류(`joule.temperature2d` 영역 문서, `joule.steady3d`, `joule.transient3d`)에서 됩니다. 표는 physmat이 주는 대로 읽습니다: 인쇄 점 사이에서 1/σ가 선형이고 외삽하지 않으며, Newton의 도함수는 −σ²에 비저항 기울기를 곱한 것입니다.
  - 표 밖의 초기·고정·주위 온도는 풀이 전에 기록과 범위를 밝혀 `E-DOMAIN`입니다. 풀이가 표를 벗어나면 `materials.<m>.electrical_conductivity`에서 `E-DOMAIN`이며 도달한 온도(3D에서는 반복이나 시간 걸음도)를 밝힙니다.
  - 그런 표가 없는 기록은 이유와 함께 거부하고, 참조 옆의 `linear_resistivity` 키도 거부합니다(두 번 정의).
  - 요약이 기록, 보간, 범위, 불확도, 출처를 밝힙니다([자세히](packages/simcase/electric_joule.md)).
