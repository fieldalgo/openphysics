# Added

## English

- `simcase`: **`thermal.transient2d` region documents and `thermal.transient3d` documents read a `temperature_table` thermal_conductivity too.** Each interval runs galerkin's k(T) Newton iteration; the summary adds `thermal_conductivity_model` and one `newton_residuals` list per interval, and a document without a table gives the same result as before. A table the solve leaves is refused at `materials.<m>.thermal_conductivity` (`E-DOMAIN`), also when galerkin's Newton step cannot stay inside a table without naming the model (in all four heat kinds: the table material nearest to leaving its range is named) and when the 2D transient engine wraps the failure in its step error. `thermal.transient3d`'s energy-balance check scales with each table's smallest k. Joule, thermoelastic and multiphysics documents still refuse a table by name, and Studio still refuses it on every heat route ([details](docs/packages/simcase/thermal_conductivity_table.md)).

## 한국어

- `simcase`: **`thermal.transient2d` 영역 문서와 `thermal.transient3d` 문서도 `temperature_table` 열전도도를 읽습니다.** 구간마다 galerkin의 k(T) Newton 반복을 돌리고, 요약에 `thermal_conductivity_model`과 구간마다 `newton_residuals` 목록 하나가 더해지며, 표가 없는 문서의 결과는 이전과 같습니다. 풀이가 벗어나는 표는 `materials.<m>.thermal_conductivity`에서 거부합니다(`E-DOMAIN`). galerkin의 Newton 걸음이 표 안에 머물지 못하면서 모형 이름을 말하지 않을 때(네 열 종류 모두: 범위 끝에 가장 가까운 표 재료를 밝힘)와 2D 과도 엔진이 실패를 걸음 오류로 감쌀 때도 같습니다. `thermal.transient3d`의 에너지 수지 검사는 각 표의 가장 작은 k로 척도를 잡습니다. 줄 열·열탄성·다중물리 문서는 여전히 표를 이름으로 거부하고, Studio도 모든 열 경로에서 여전히 거부합니다([자세히](packages/simcase/thermal_conductivity_table.md)).
