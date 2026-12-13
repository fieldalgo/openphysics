# Added

## English

- `simcase`: **Studio and the CAD worker read, validate and save CAD document version 10.** Versions 1–9 are upgraded in memory; from version 9 the version changes and an empty `studies` list is appended after `conditions`. The readers check, with the same code, pointer and parameters in Studio and the worker: the material properties `density`, `specific_heat` and `electrical_conductivity` (each above 0 and at most 10⁵ kg/m³, 10⁵ J/(kg·K) and 10⁹ S/m), the `potential` condition (−10⁶ to 10⁶ V) in its own electric category, so that a face can carry one thermal, one electric and one mesh size condition, and up to 16 studies of kind `transient_heat`, `electric` or `joule` with their initial temperature and time grid (1–10000 whole steps, `save_every` up to the steps and at most 201 saved times, an end time of 10⁻⁶ to 10⁹ s). A heat record may embed a document of version 6 to 10. The solves of the new studies follow in later changes. [CAD document version 10](docs/packages/simcase/cad_document_v10.md).

## 한국어

- `simcase`: **Studio와 CAD 작업기가 CAD 문서 버전 10을 읽고 검사하고 저장합니다.** 버전 1–9는 메모리에서 올리며, 버전 9에서는 버전이 바뀌고 `conditions` 뒤에 빈 `studies` 목록이 붙습니다. 읽기는 Studio와 작업기에서 같은 코드, 포인터, 매개변수로 다음을 검사합니다: 재료 속성 `density`, `specific_heat`, `electrical_conductivity`(각각 0 초과, 10⁵ kg/m³, 10⁵ J/(kg·K), 10⁹ S/m 이하), 자기 전기 범주의 `potential` 조건(−10⁶에서 10⁶ V; 한 면에 열 조건, 전기 조건, 메시 크기 조건을 하나씩 둘 수 있음), 그리고 초기 온도와 시간 격자(1–10000의 정수 걸음, 걸음 수 이하이고 저장 시각이 201개 이하인 `save_every`, 10⁻⁶에서 10⁹ s의 끝 시각)를 가진 `transient_heat`, `electric`, `joule` 종류의 스터디 16개 이하. 열 기록은 버전 6부터 10까지의 문서를 품을 수 있습니다. 새 스터디의 풀이는 이후 변경에서 들어옵니다. [CAD 문서 버전 10](packages/simcase/cad_document_v10.md).
